import base64
import binascii
import csv
import os
import shutil
import subprocess
import tempfile
import time
import uuid
try:
    import resource
except Exception:
    resource = None
import dash
import pandas as pd
from dash import html, dcc, dash_table, callback, Output, Input, State
from dash.exceptions import PreventUpdate
import dash_bootstrap_components as dbc
from dash_iconify import DashIconify
from functions import format_dda_result


dash.register_page(__name__, path='/dda')

# In-memory task registry for long-running DDA processing jobs.
PROCESS_TASKS = {}
STANDARDS_CACHE = {}
MAX_STANDARDS_OPTIONS = max(100, int(os.getenv('DDA_MAX_STANDARDS_OPTIONS', '3000')))
MAX_UPLOAD_SIZE_MB = max(1, int(os.getenv('DDA_MAX_UPLOAD_MB', '512')))
MAX_CONCURRENT_DDA_JOBS = max(1, int(os.getenv('DDA_MAX_CONCURRENT_JOBS', '1')))
MAX_STANDARDS_CACHE_ENTRIES = max(1, int(os.getenv('DDA_MAX_STANDARDS_CACHE_ENTRIES', '6')))


def _upload_size_too_large(file_path):
    if not file_path or not os.path.exists(file_path):
        return False
    max_bytes = MAX_UPLOAD_SIZE_MB * 1024 * 1024
    return os.path.getsize(file_path) > max_bytes


def _estimate_payload_size_bytes(contents):
    if not contents:
        return 0

    payload = contents.split(',', 1)[1] if ',' in contents else contents
    if not payload:
        return 0

    payload_length = len(payload)
    padding = 0
    if payload.endswith('=='):
        padding = 2
    elif payload.endswith('='):
        padding = 1

    return max(0, ((payload_length * 3) // 4) - padding)


def _decode_payload_to_file(contents, destination_path, chunk_chars=4 * 1024 * 1024):
    payload = contents.split(',', 1)[1] if ',' in contents else contents
    if payload is None:
        raise ValueError('Missing upload payload.')

    remainder = ''
    with open(destination_path, 'wb') as f:
        for start in range(0, len(payload), chunk_chars):
            segment = remainder + payload[start:start + chunk_chars]
            usable_length = len(segment) - (len(segment) % 4)
            if usable_length > 0:
                decoded = base64.b64decode(segment[:usable_length], validate=True)
                f.write(decoded)
            remainder = segment[usable_length:]

        if remainder:
            padded = remainder + ('=' * ((4 - (len(remainder) % 4)) % 4))
            decoded = base64.b64decode(padded, validate=True)
            f.write(decoded)


def _persist_uploaded_named_file(contents, filename, expected_filename, upload_prefix):
    if contents is None:
        return None, None, None

    if not filename or str(filename).lower() != expected_filename:
        return None, None, f'Please upload a file named {expected_filename}.'

    estimated_size_bytes = _estimate_payload_size_bytes(contents)
    if estimated_size_bytes > (MAX_UPLOAD_SIZE_MB * 1024 * 1024):
        return None, None, f'Uploaded file is too large (> {MAX_UPLOAD_SIZE_MB} MB).'

    upload_dir = tempfile.mkdtemp(prefix=upload_prefix)
    upload_path = os.path.join(upload_dir, expected_filename)
    try:
        _decode_payload_to_file(contents, upload_path)
    except (binascii.Error, ValueError):
        shutil.rmtree(upload_dir, ignore_errors=True)
        return None, None, f'Unable to decode uploaded file. Please re-export {expected_filename} and try again.'
    except Exception:
        shutil.rmtree(upload_dir, ignore_errors=True)
        return None, None, f'Unexpected upload error while storing {expected_filename}.'

    if _upload_size_too_large(upload_path):
        shutil.rmtree(upload_dir, ignore_errors=True)
        return None, None, f'Uploaded file is too large (> {MAX_UPLOAD_SIZE_MB} MB).'

    return upload_path, upload_dir, None


def _cleanup_standards_cache(upload_dir):
    if not upload_dir:
        return

    keys_to_remove = []
    for key in STANDARDS_CACHE:
        cached_path = key[0]
        if cached_path.startswith(upload_dir):
            keys_to_remove.append(key)

    for key in keys_to_remove:
        STANDARDS_CACHE.pop(key, None)


def _build_upload_preview_label(label, upload_path, filename):
    if not upload_path:
        return html.Div(f'No {label} uploaded yet.', style={'color': '#666'})

    if not filename:
        return html.Div(f'Please upload {label}.', style={'color': '#b02a37'})

    if _upload_size_too_large(upload_path):
        return html.Div(
            f'Uploaded {label} is too large (> {MAX_UPLOAD_SIZE_MB} MB). Please reduce file size before processing.',
            style={'color': '#b02a37'}
        )

    return html.Div(f'{label} uploaded successfully.', style={'color': '#198754'})


def _read_unique_standards(upload_path, source_col):
    unique_values = set()
    truncated = False

    with open(upload_path, 'r', encoding='utf-8', errors='replace', newline='') as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames or source_col not in reader.fieldnames:
            raise KeyError(source_col)

        for row in reader:
            value = row.get(source_col)
            if value is None:
                continue
            value = str(value).strip()
            if value == '':
                continue

            unique_values.add(value)
            if len(unique_values) > MAX_STANDARDS_OPTIONS:
                truncated = True
                break

    return sorted(unique_values)[:MAX_STANDARDS_OPTIONS], truncated


def _build_memory_limiter():
    if os.name != 'posix' or resource is None:
        return None

    try:
        max_memory_mb = int(os.getenv('DDA_R_MAX_MEMORY_MB', '0'))
    except Exception:
        max_memory_mb = 0

    if max_memory_mb <= 0:
        return None

    max_bytes = max_memory_mb * 1024 * 1024

    def _limit_process_memory():
        try:
            resource.setrlimit(resource.RLIMIT_AS, (max_bytes, max_bytes))
        except Exception:
            pass
        try:
            resource.setrlimit(resource.RLIMIT_DATA, (max_bytes, max_bytes))
        except Exception:
            pass

    return _limit_process_memory


def _read_file_tail(file_path, max_bytes=8000):
    """Read at most the tail of a text file to keep error handling memory-safe."""
    if not file_path or not os.path.exists(file_path):
        return ''

    try:
        with open(file_path, 'rb') as f:
            f.seek(0, os.SEEK_END)
            file_size = f.tell()
            start = max(0, file_size - max_bytes)
            f.seek(start)
            data = f.read().decode('utf-8', errors='replace')
            return data.strip()
    except Exception:
        return ''


def _count_active_tasks_and_cleanup_finished():
    active_count = 0
    finished_task_ids = []

    for existing_task_id, task in list(PROCESS_TASKS.items()):
        process = task.get('process')
        if process is None:
            finished_task_ids.append(existing_task_id)
            continue

        if process.poll() is None:
            active_count += 1
            continue

        try:
            task['stdout_handle'].close()
            task['stderr_handle'].close()
        except Exception:
            pass
        finished_task_ids.append(existing_task_id)

    for finished_task_id in finished_task_ids:
        PROCESS_TASKS.pop(finished_task_id, None)

    return active_count


layout = [
    html.Nav(className='navbar navbar-expand-md navbar-default', children=[
        html.Div(className='container-fluid', children=[
            html.A(className='navbar-brand', href='/', children=[
                html.Img(className='custom-image', src='/assets/PRIME_logo.png', height='50px')
            ]),
            html.Div(id='navbar-collapse-856330', className='collapse navbar-collapse', children=[
                html.Ul(className='nav navbar-nav nav-underline', children=[
                    html.Li(className='nav-item', children=[
                        html.A(className='nav-link', href='/', children=[
                            DashIconify(icon='mdi-light:home', width=30, height=30, rotate=0),
                            'Homepage'
                        ])
                    ]),
                    html.Li(className='nav-item', children=[
                        html.A(className='nav-link', href='explore', children=[
                            DashIconify(icon='fluent-mdl2:explore-data', width=30, height=30, rotate=0),
                            'Explore Data'
                        ])
                    ]),
                    dbc.DropdownMenu(
                        label=html.Span([
                            DashIconify(icon='uim:process', width=30, height=30, rotate=0, style={'marginRight': '8px'}),
                            'Process Data'
                        ]),
                        color='light',
                        className='nav-item',
                        toggle_class_name='dropdown-toggle',
                        children=[
                            dbc.DropdownMenuItem('Normal IP DIA-NN Data Process', href='normal'),
                            dbc.DropdownMenuItem('Condition Comparison DIA-NN Data Process', href='cond'),
                            dbc.DropdownMenuItem('Whole Proteomics DIA-NN Data Process', href='whole'),
                        ],
                        nav=True,
                        in_navbar=True,
                        direction='down'
                    ),
                    html.Li(className='nav-item', children=[
                        html.A(className='nav-link', href='results', children=[
                            DashIconify(icon='stash:search-results-solid', width=30, height=30, rotate=0),
                            'Show Results'
                        ])
                    ]),
                    html.Li(className='nav-item', children=[
                        html.A(className='nav-link', href='functional', children=[
                            DashIconify(icon='mdi:chart-box-outline', width=30, height=30, rotate=0),
                            'Functional Profiling'
                        ])
                    ]),
                    html.Li(className='nav-item', children=[
                        html.A(className='nav-link', href='network', children=[
                            DashIconify(icon='mdi:graph-outline', width=30, height=30, rotate=0),
                            'Protein Network'
                        ])
                    ]),
                    html.Li(className='nav-item', children=[
                        html.A(className='nav-link active', href='dda', children=[
                            DashIconify(icon='mdi:flask-outline', width=30, height=30, rotate=0),
                            'DDA data preparation'
                        ])
                    ]),
                    html.Li(className='nav-item', children=[
                        html.A(className='nav-link', href='document', children=[
                            DashIconify(icon='basil:document-outline', width=30, height=30, rotate=0),
                            'Documents'
                        ])
                    ])
                ])
            ])
        ])
    ]),
    html.Div(className='container', children=[
        dbc.Row([
            dbc.Col(dbc.Card([
                dbc.CardHeader('Input Section (Placeholder)'),
                dbc.CardBody([
                    html.P('Required input: msstats.csv', style={'fontWeight': '600', 'marginBottom': '8px'}),
                    dcc.Upload(
                        id='upload-data-dda-placeholder',
                        children=html.Div([
                            'Drag and Drop or ',
                            html.A('Select msstats.csv')
                        ]),
                        accept='.csv',
                        style={
                            'width': '100%',
                            'height': '100%',
                            'lineHeight': '60px',
                            'borderWidth': '1px',
                            'borderStyle': 'dashed',
                            'borderRadius': '5px',
                            'textAlign': 'center'
                        },
                        multiple=False
                    ),
                    html.P('Required input: Annotation.csv', style={'fontWeight': '600', 'marginBottom': '8px', 'marginTop': '14px'}),
                    dcc.Upload(
                        id='upload-data-dda-annotation',
                        children=html.Div([
                            'Drag and Drop or ',
                            html.A('Select Annotation.csv')
                        ]),
                        accept='.csv',
                        style={
                            'width': '100%',
                            'height': '100%',
                            'lineHeight': '60px',
                            'borderWidth': '1px',
                            'borderStyle': 'dashed',
                            'borderRadius': '5px',
                            'textAlign': 'center'
                        },
                        multiple=False
                    ),
                    html.Div(id='dda-annotation-upload-preview', style={'marginTop': '12px'}),
                    html.Div(id='dda-upload-preview', style={'marginTop': '12px'})
                ])
            ]), width=12)
        ], className='g-3 mb-4'),
        dbc.Row([
            dbc.Col(dbc.Card([
                dbc.CardHeader('DDA Processing Method'),
                dbc.CardBody([
                    html.P('Step 1. Choose log transformation', style={'fontWeight': '600', 'marginBottom': '6px'}),
                    dbc.RadioItems(
                        id='dda-log-transformation',
                        options=[
                            {'label': 'Log2', 'value': 'log2'},
                            {'label': 'Log10', 'value': 'log10'}
                        ],
                        value='log2',
                        inline=True,
                        style={'marginBottom': '14px'}
                    ),

                    html.P('Step 2. Choose normalization method', style={'fontWeight': '600', 'marginBottom': '6px'}),
                    dcc.Dropdown(
                        id='dda-normalization-method',
                        options=[
                            {'label': 'None', 'value': 'none'},
                            {'label': 'Equalize medians', 'value': 'equalize_medians'},
                            {'label': 'Quantile', 'value': 'quantile'},
                            {'label': 'Global standards', 'value': 'global_standards'}
                        ],
                        value='equalize_medians',
                        clearable=False,
                        searchable=False,
                        style={'marginBottom': '14px'}
                    ),
                    html.Div(
                        id='dda-global-standards-options',
                        style={'display': 'none', 'marginBottom': '14px'},
                        children=[
                            html.P('Choose type of standards', style={'fontWeight': '600', 'marginBottom': '6px'}),
                            dbc.RadioItems(
                                id='dda-standards-type',
                                options=[
                                    {'label': 'Proteins', 'value': 'proteins'},
                                    {'label': 'Peptides', 'value': 'peptides'}
                                ],
                                value='proteins',
                                inline=True,
                                style={'marginBottom': '8px'}
                            ),
                            dcc.Dropdown(
                                id='dda-standards-selection',
                                options=[],
                                value=[],
                                multi=True,
                                placeholder='Upload msstats.csv to load standards'
                            ),
                            html.Div(
                                id='dda-standards-selection-message',
                                style={'fontSize': '12px', 'color': '#666', 'marginTop': '6px'}
                            )
                        ]
                    ),

                    html.P('Step 3. Select features', style={'fontWeight': '600', 'marginBottom': '6px'}),
                    dbc.RadioItems(
                        id='dda-feature-selection',
                        options=[
                            {'label': 'Use all features', 'value': 'all_features'},
                            {'label': 'Use top N features', 'value': 'top_n_features'},
                            {'label': 'Remove uninformative features & outliers', 'value': 'remove_uninformative_outliers'}
                        ],
                        value='all_features',
                        style={'marginBottom': '8px'}
                    ),
                    html.Div(
                        id='dda-top-n-container',
                        style={'display': 'none'},
                        children=dbc.InputGroup(
                            [
                                dbc.InputGroupText('Top N'),
                                dbc.Input(id='dda-top-n-features', type='number', min=1, value=20)
                            ],
                            style={'maxWidth': '220px', 'marginBottom': '14px'}
                        )
                    ),

                    html.P('Step 4. Imputation', style={'fontWeight': '600', 'marginBottom': '6px'}),
                    dbc.RadioItems(
                        id='dda-imputation',
                        options=[
                            {'label': 'Yes', 'value': 'yes'},
                            {'label': 'No', 'value': 'no'}
                        ],
                        value='yes',
                        inline=True
                    ),

                    html.P('Step 5. Remove runs with over 50% missing values', style={'fontWeight': '600', 'marginTop': '14px', 'marginBottom': '6px'}),
                    dbc.RadioItems(
                        id='dda-remove-high-missing-runs',
                        options=[
                            {'label': 'Yes', 'value': 'yes'},
                            {'label': 'No', 'value': 'no'}
                        ],
                        value='no',
                        inline=True
                    ),

                    dbc.Button(
                        'Run DDA Processing',
                        id='dda-run-processing',
                        color='primary',
                        className='mt-3'
                    ),
                    html.Div(
                        id='dda-progress-container',
                        style={'display': 'none', 'marginTop': '10px'},
                        children=[
                            dbc.Progress(
                                id='dda-progress-bar',
                                value=0,
                                label='0%',
                                color='info',
                                striped=True,
                                animated=True,
                                style={'height': '22px'}
                            )
                        ]
                    ),
                    html.Div(id='dda-process-message', style={'marginTop': '10px'}),
                    html.Div(
                        id='dda-download-container',
                        style={'display': 'none', 'marginTop': '10px'},
                        children=[
                            dbc.Button(
                                'Download Result Table',
                                id='dda-download-button',
                                color='success'
                            )
                        ]
                    ),
                    html.Div(
                        id='dda-prime-download-container',
                        style={'display': 'none', 'marginTop': '10px'},
                        children=[
                            dbc.Button(
                                'PRIME format output',
                                id='dda-prime-download-button',
                                color='secondary'
                            )
                        ]
                    ),
                    dcc.Store(id='dda-result-path'),
                    dcc.Store(id='dda-prime-format-path'),
                    dcc.Store(id='dda-upload-path'),
                    dcc.Store(id='dda-upload-dir'),
                    dcc.Store(id='dda-upload-error'),
                    dcc.Store(id='dda-annotation-path'),
                    dcc.Store(id='dda-annotation-dir'),
                    dcc.Store(id='dda-annotation-error'),
                    dcc.Store(id='dda-task-id'),
                    dcc.Interval(id='dda-progress-interval', interval=1000, n_intervals=0, disabled=True),
                    dcc.Download(id='dda-download-result'),
                    dcc.Download(id='dda-download-prime-format')
                ])
            ]), width=12)
        ], className='g-3 mb-4')
    ])
]


@callback(
    Output('dda-upload-path', 'data'),
    Output('dda-upload-dir', 'data'),
    Output('dda-upload-error', 'data'),
    Input('upload-data-dda-placeholder', 'contents'),
    State('upload-data-dda-placeholder', 'filename'),
    State('dda-upload-dir', 'data')
)
def persist_uploaded_msstats(contents, filename, previous_upload_dir):
    if previous_upload_dir:
        shutil.rmtree(previous_upload_dir, ignore_errors=True)
        _cleanup_standards_cache(previous_upload_dir)
    return _persist_uploaded_named_file(contents, filename, 'msstats.csv', 'dda_upload_')


@callback(
    Output('dda-annotation-path', 'data'),
    Output('dda-annotation-dir', 'data'),
    Output('dda-annotation-error', 'data'),
    Input('upload-data-dda-annotation', 'contents'),
    State('upload-data-dda-annotation', 'filename'),
    State('dda-annotation-dir', 'data')
)
def persist_uploaded_annotation(contents, filename, previous_upload_dir):
    if previous_upload_dir:
        shutil.rmtree(previous_upload_dir, ignore_errors=True)

    return _persist_uploaded_named_file(contents, filename, 'annotation.csv', 'dda_annotation_')


@callback(
    Output('dda-upload-preview', 'children'),
    Input('dda-upload-path', 'data'),
    State('upload-data-dda-placeholder', 'filename'),
    State('dda-upload-error', 'data')
)
def preview_msstats_upload(upload_path, filename, upload_error):
    if upload_error:
        return html.Div(upload_error, style={'color': '#b02a37'})

    if upload_path is None:
        return html.Div('No file uploaded yet.', style={'color': '#666'})

    if not filename or str(filename).lower() != 'msstats.csv':
        return html.Div('Please upload a file named msstats.csv.', style={'color': '#b02a37'})

    if _upload_size_too_large(upload_path):
        return html.Div(
            f'Uploaded file is too large (> {MAX_UPLOAD_SIZE_MB} MB). Please reduce file size before processing.',
            style={'color': '#b02a37'}
        )

    try:
        df = pd.read_csv(upload_path, nrows=10)
    except Exception as e:
        return html.Div(f'Error reading uploaded CSV: {str(e)}', style={'color': '#b02a37'})

    if df.empty:
        return html.Div('Uploaded msstats.csv is empty.', style={'color': '#b02a37'})

    preview_df = df
    return html.Div([
        html.Div(f'Showing top 10 rows of {filename}', style={'fontWeight': '600', 'marginBottom': '8px'}),
        dash_table.DataTable(
            columns=[{'name': c, 'id': c} for c in preview_df.columns],
            data=preview_df.to_dict('records'),
            page_size=10,
            style_table={'overflowX': 'auto'},
            style_cell={'textAlign': 'left', 'fontSize': '12px', 'padding': '8px'},
            style_header={'fontWeight': 'bold', 'backgroundColor': '#f8f9fa'}
        )
    ])


@callback(
    Output('dda-annotation-upload-preview', 'children'),
    Input('dda-annotation-path', 'data'),
    State('upload-data-dda-annotation', 'filename'),
    State('dda-annotation-error', 'data')
)
def preview_annotation_upload(upload_path, filename, upload_error):
    if upload_error:
        return html.Div(upload_error, style={'color': '#b02a37'})

    if upload_path is None:
        return html.Div('No file uploaded yet.', style={'color': '#666'})

    if not filename or str(filename).lower() != 'annotation.csv':
        return html.Div('Please upload a file named Annotation.csv.', style={'color': '#b02a37'})

    try:
        if os.path.getsize(upload_path) <= 0:
            return html.Div('Uploaded Annotation.csv is empty.', style={'color': '#b02a37'})
    except Exception as e:
        return html.Div(f'Error reading uploaded CSV: {str(e)}', style={'color': '#b02a37'})

    return html.Div('Annotation.csv uploaded successfully.', style={'color': '#198754', 'fontWeight': '600'})


@callback(
    Output('dda-global-standards-options', 'style'),
    Input('dda-normalization-method', 'value')
)
def toggle_global_standards_options(normalization_method):
    if normalization_method != 'global_standards':
        return {'display': 'none'}

    return {'display': 'block', 'marginBottom': '14px'}


@callback(
    Output('dda-standards-selection', 'options'),
    Output('dda-standards-selection', 'placeholder'),
    Output('dda-standards-selection-message', 'children'),
    Input('dda-upload-path', 'data'),
    State('upload-data-dda-placeholder', 'filename'),
    State('dda-upload-error', 'data'),
    Input('dda-normalization-method', 'value'),
    Input('dda-standards-type', 'value')
)
def update_standards_selection(upload_path, filename, upload_error, normalization_method, standards_type):
    if normalization_method != 'global_standards':
        return [], 'Select standards', ''

    if upload_error:
        return [], 'Upload msstats.csv to load standards', upload_error

    if upload_path is None or not filename or str(filename).lower() != 'msstats.csv':
        return [], 'Upload msstats.csv to load standards', 'Please upload a file named msstats.csv.'

    if _upload_size_too_large(upload_path):
        return [], 'File too large for standards extraction', f'File exceeds {MAX_UPLOAD_SIZE_MB} MB limit.'

    source_col = 'ProteinName' if standards_type == 'proteins' else 'PeptideSequence'
    try:
        stat = os.stat(upload_path)
    except Exception as e:
        return [], 'Unable to read msstats.csv', f'Error reading uploaded CSV: {str(e)}'

    cache_key = (upload_path, source_col, stat.st_mtime_ns, stat.st_size)
    cached = STANDARDS_CACHE.get(cache_key)

    if cached is not None:
        unique_values, truncated = cached
    else:
        try:
            unique_values, truncated = _read_unique_standards(upload_path, source_col)
        except KeyError:
            return [], f"Column '{source_col}' not found", f"Required column '{source_col}' was not found in msstats.csv."
        except Exception as e:
            return [], 'Unable to load standards', f'Error parsing standards column: {str(e)}'

        STANDARDS_CACHE[cache_key] = (unique_values, truncated)
        while len(STANDARDS_CACHE) > MAX_STANDARDS_CACHE_ENTRIES:
            STANDARDS_CACHE.pop(next(iter(STANDARDS_CACHE)), None)

    options = [{'label': v, 'value': v} for v in unique_values]

    label = 'proteins' if standards_type == 'proteins' else 'peptides'
    if truncated:
        return (
            options,
            f'Select {label} (first {MAX_STANDARDS_OPTIONS})',
            f"Loaded first {MAX_STANDARDS_OPTIONS} unique {label} from {source_col} to keep memory usage bounded."
        )

    return options, f'Select {label}', f'{len(options)} {label} loaded from {source_col}.'


@callback(
    Output('dda-top-n-container', 'style'),
    Input('dda-feature-selection', 'value')
)
def toggle_top_n_container(feature_selection):
    if feature_selection == 'top_n_features':
        return {'display': 'block'}
    return {'display': 'none'}


@callback(
    Output('dda-prime-format-path', 'data'),
    Input('dda-result-path', 'data'),
    State('dda-annotation-path', 'data'),
)
def build_prime_formatted_output(result_path, annotation_path):
    if not result_path or not os.path.exists(result_path):
        return None

    formatted_path = os.path.join(os.path.dirname(result_path), 'PRIME_format_output.csv')
    try:
        format_dda_result(result_path, formatted_path, annotation_csv=annotation_path)
    except Exception as e:
        print(f'Error formatting DDA result for PRIME download: {e}', flush=True)
        return None

    return formatted_path


@callback(
    Output('dda-prime-download-container', 'style'),
    Input('dda-prime-format-path', 'data')
)
def toggle_prime_download_container(formatted_path):
    if not formatted_path:
        return {'display': 'none', 'marginTop': '10px'}
    return {'display': 'block', 'marginTop': '10px'}


@callback(
    Output('dda-process-message', 'children'),
    Output('dda-result-path', 'data'),
    Output('dda-download-container', 'style'),
    Output('dda-progress-container', 'style'),
    Output('dda-progress-bar', 'value'),
    Output('dda-progress-bar', 'label'),
    Output('dda-progress-bar', 'color'),
    Output('dda-progress-bar', 'striped'),
    Output('dda-progress-bar', 'animated'),
    Output('dda-progress-interval', 'disabled'),
    Output('dda-progress-interval', 'n_intervals'),
    Output('dda-task-id', 'data'),
    Input('dda-run-processing', 'n_clicks'),
    Input('dda-progress-interval', 'n_intervals'),
    State('dda-upload-path', 'data'),
    State('upload-data-dda-placeholder', 'filename'),
    State('dda-annotation-path', 'data'),
    State('upload-data-dda-annotation', 'filename'),
    State('dda-log-transformation', 'value'),
    State('dda-normalization-method', 'value'),
    State('dda-standards-type', 'value'),
    State('dda-standards-selection', 'value'),
    State('dda-feature-selection', 'value'),
    State('dda-top-n-features', 'value'),
    State('dda-imputation', 'value'),
    State('dda-remove-high-missing-runs', 'value'),
    State('dda-task-id', 'data'),
    prevent_initial_call=True
)
def run_or_poll_dda_processing(
    n_clicks,
    n_intervals,
    upload_path,
    filename,
    annotation_path,
    annotation_filename,
    log_transformation,
    normalization_method,
    standards_type,
    standards_selection,
    feature_selection,
    top_n_features,
    imputation,
    remove_high_missing_runs,
    task_id
):
    ctx = dash.callback_context
    if not ctx.triggered:
        raise PreventUpdate

    trigger = ctx.triggered[0]['prop_id'].split('.')[0]

    hidden_download = {'display': 'none'}
    shown_download = {'display': 'block', 'marginTop': '10px'}
    hidden_progress = {'display': 'none'}
    shown_progress = {'display': 'block', 'marginTop': '10px'}

    if trigger == 'dda-run-processing':
        if not n_clicks:
            raise PreventUpdate

        active_task_count = _count_active_tasks_and_cleanup_finished()
        if active_task_count >= MAX_CONCURRENT_DDA_JOBS:
            return (
                html.Div(
                    f'Another DDA processing job is already running. This server allows up to {MAX_CONCURRENT_DDA_JOBS} concurrent DDA job(s). Please wait and try again.',
                    style={'color': '#b02a37'}
                ),
                None,
                hidden_download,
                hidden_progress,
                0,
                '0%',
                'warning',
                True,
                True,
                True,
                0,
                None
            )

        if upload_path is None or not filename or str(filename).lower() != 'msstats.csv':
            return (
                html.Div('Please upload a file named msstats.csv.', style={'color': '#b02a37'}),
                None,
                hidden_download,
                hidden_progress,
                0,
                '0%',
                'info',
                True,
                True,
                True,
                0,
                None
            )

        if annotation_path is None or not annotation_filename or str(annotation_filename).lower() != 'annotation.csv':
            return (
                html.Div('Please upload a file named Annotation.csv.', style={'color': '#b02a37'}),
                None,
                hidden_download,
                hidden_progress,
                0,
                '0%',
                'info',
                True,
                True,
                True,
                0,
                None
            )

        if _upload_size_too_large(upload_path):
            return (
                html.Div(f'Input file exceeds {MAX_UPLOAD_SIZE_MB} MB limit. Please process a smaller dataset.', style={'color': '#b02a37'}),
                None,
                hidden_download,
                hidden_progress,
                0,
                '0%',
                'info',
                True,
                True,
                True,
                0,
                None
            )

        if normalization_method == 'global_standards' and (not standards_selection or len(standards_selection) == 0):
            return (
                html.Div('Please select at least one standard for global standards normalization.', style={'color': '#b02a37'}),
                None,
                hidden_download,
                hidden_progress,
                0,
                '0%',
                'info',
                True,
                True,
                True,
                0,
                None
            )

        temp_dir = tempfile.mkdtemp(prefix='dda_process_')
        input_path = os.path.join(temp_dir, 'msstats.csv')
        annotation_input_path = os.path.join(temp_dir, 'Annotation.csv')
        try:
            shutil.copy2(upload_path, input_path)
            shutil.copy2(annotation_path, annotation_input_path)
        except Exception as e:
            return (
                html.Div(f'Unable to prepare input file: {str(e)}', style={'color': '#b02a37'}),
                None,
                hidden_download,
                hidden_progress,
                0,
                '0%',
                'info',
                True,
                True,
                True,
                0,
                None
            )

        script_path = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', 'DDA Data process.R'))
        if not os.path.exists(script_path):
            return (
                html.Div('Could not find DDA Data process.R script.', style={'color': '#b02a37'}),
                None,
                hidden_download,
                hidden_progress,
                0,
                '0%',
                'info',
                True,
                True,
                True,
                0,
                None
            )

        standards_value = ''
        if isinstance(standards_selection, list):
            standards_value = '|'.join([str(v) for v in standards_selection if str(v).strip() != ''])

        try:
            top_n_value = int(top_n_features) if top_n_features is not None else 20
        except Exception:
            top_n_value = 20

        cmd = [
            'Rscript',
            script_path,
            f'rootDir={temp_dir}',
            'inputFile=msstats.csv',
            f'logTransform={log_transformation}',
            f'normalization={normalization_method}',
            f'standardsType={standards_type}',
            f'standards={standards_value}',
            f'featureSelection={feature_selection}',
            f'topN={top_n_value}',
            f'imputation={imputation}',
            f'removeHighMissingRuns={remove_high_missing_runs}',
            'missingRunThreshold=0.5',
            'outputFile=Protein_level_DDA_results.csv'
        ]

        stdout_path = os.path.join(temp_dir, 'r_stdout.log')
        stderr_path = os.path.join(temp_dir, 'r_stderr.log')

        try:
            stdout_handle = open(stdout_path, 'w', encoding='utf-8')
            stderr_handle = open(stderr_path, 'w', encoding='utf-8')
            process = subprocess.Popen(
                cmd,
                stdout=stdout_handle,
                stderr=stderr_handle,
                text=True,
                preexec_fn=_build_memory_limiter()
            )
        except Exception as e:
            try:
                stdout_handle.close()
                stderr_handle.close()
            except Exception:
                pass
            return (
                html.Div(f'Failed to run Rscript: {str(e)}', style={'color': '#b02a37'}),
                None,
                hidden_download,
                hidden_progress,
                0,
                '0%',
                'info',
                True,
                True,
                True,
                0,
                None
            )

        new_task_id = str(uuid.uuid4())
        PROCESS_TASKS[new_task_id] = {
            'process': process,
            'start_time': time.time(),
            'output_path': os.path.join(temp_dir, 'Protein_level_DDA_results.csv'),
            'stdout_path': stdout_path,
            'stderr_path': stderr_path,
            'stdout_handle': stdout_handle,
            'stderr_handle': stderr_handle,
        }

        return (
            html.Div('DDA processing started...', style={'color': '#0d6efd'}),
            None,
            hidden_download,
            shown_progress,
            5,
            '5%',
            'info',
            True,
            True,
            False,
            0,
            new_task_id
        )

    # Interval polling branch
    if trigger == 'dda-progress-interval':
        if not task_id or task_id not in PROCESS_TASKS:
            return (
                html.Div('No active process.', style={'color': '#666'}),
                None,
                hidden_download,
                hidden_progress,
                0,
                '0%',
                'info',
                True,
                True,
                True,
                n_intervals,
                None
            )

        task = PROCESS_TASKS[task_id]
        process = task['process']
        return_code = process.poll()

        if return_code is None:
            elapsed = time.time() - task['start_time']
            progress_value = min(95, max(10, int(5 + elapsed * 8)))
            return (
                html.Div('DDA processing in progress...', style={'color': '#0d6efd'}),
                None,
                hidden_download,
                shown_progress,
                progress_value,
                f'{progress_value}%',
                'info',
                True,
                True,
                False,
                n_intervals,
                task_id
            )

        try:
            task['stdout_handle'].close()
            task['stderr_handle'].close()
        except Exception:
            pass

        output_path = task['output_path']
        PROCESS_TASKS.pop(task_id, None)

        if return_code != 0:
            err = _read_file_tail(task.get('stderr_path')) or 'Unknown R processing error.'
            return (
                html.Div(f'R processing failed: {err}', style={'color': '#b02a37'}),
                None,
                hidden_download,
                shown_progress,
                100,
                'Failed',
                'danger',
                False,
                False,
                True,
                n_intervals,
                None
            )

        if not os.path.exists(output_path):
            return (
                html.Div('Processing finished but output file was not generated.', style={'color': '#b02a37'}),
                None,
                hidden_download,
                shown_progress,
                100,
                'Failed',
                'danger',
                False,
                False,
                True,
                n_intervals,
                None
            )

        return (
            html.Div('DDA processing completed successfully. Click below to download the result table.', style={'color': '#198754'}),
            output_path,
            shown_download,
            shown_progress,
            100,
            '100%',
            'success',
            False,
            False,
            True,
            n_intervals,
            None
        )

    raise PreventUpdate


@callback(
    Output('dda-download-result', 'data'),
    Input('dda-download-button', 'n_clicks'),
    State('dda-result-path', 'data'),
    prevent_initial_call=True
)
def download_dda_result(n_clicks, result_path):
    if not n_clicks or not result_path or not os.path.exists(result_path):
        raise PreventUpdate
    return dcc.send_file(result_path)


@callback(
    Output('dda-download-prime-format', 'data'),
    Input('dda-prime-download-button', 'n_clicks'),
    State('dda-prime-format-path', 'data'),
    prevent_initial_call=True
)
def download_prime_format_result(n_clicks, formatted_path):
    if not n_clicks or not formatted_path or not os.path.exists(formatted_path):
        raise PreventUpdate
    return dcc.send_file(formatted_path)
