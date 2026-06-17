import base64
import csv
import os
import shutil
import subprocess
import tempfile
import time
import uuid
import dash
from dash import html, dcc, dash_table, callback, Output, Input, State
from dash.exceptions import PreventUpdate
import dash_bootstrap_components as dbc
from dash_iconify import DashIconify


dash.register_page(__name__, path='/dda')

# In-memory task registry for long-running DDA processing jobs.
PROCESS_TASKS = {}
PREVIEW_ROW_LIMIT = 10
ERROR_LOG_TAIL_BYTES = 4096


def cleanup_temp_dir(temp_dir):
    if temp_dir and os.path.isdir(temp_dir):
        shutil.rmtree(temp_dir, ignore_errors=True)


def write_uploaded_msstats_to_temp(contents, filename):
    if contents is None:
        return None, None, 'No file uploaded yet.'

    if not filename or str(filename).lower() != 'msstats.csv':
        return None, None, 'Please upload a file named msstats.csv.'

    try:
        payload = contents.split(',', 1)[1] if ',' in contents else contents
        decoded = base64.b64decode(payload)
    except Exception as exc:
        return None, None, f'Error decoding uploaded CSV: {str(exc)}'

    temp_dir = tempfile.mkdtemp(prefix='dda_upload_')
    input_path = os.path.join(temp_dir, 'msstats.csv')
    with open(input_path, 'wb') as file_handle:
        file_handle.write(decoded)

    upload_info = {
        'temp_dir': temp_dir,
        'input_path': input_path,
        'size_bytes': len(decoded),
    }
    return upload_info, input_path, None


def read_log_tail(file_path, max_bytes=ERROR_LOG_TAIL_BYTES):
    if not file_path or not os.path.exists(file_path):
        return ''

    with open(file_path, 'rb') as file_handle:
        file_handle.seek(0, os.SEEK_END)
        file_size = file_handle.tell()
        file_handle.seek(max(0, file_size - max_bytes))
        content = file_handle.read().decode('utf-8', errors='replace').strip()

    if file_size > max_bytes:
        return f'...{content}'
    return content


def build_csv_preview(file_path, filename, max_rows=PREVIEW_ROW_LIMIT):
    with open(file_path, 'r', encoding='utf-8-sig', newline='') as file_handle:
        reader = csv.DictReader(file_handle)
        columns = reader.fieldnames or []
        rows = []
        for _, row in zip(range(max_rows), reader):
            rows.append({column: row.get(column, '') for column in columns})

    if not columns:
        return html.Div('Uploaded msstats.csv does not contain a header row.', style={'color': '#b02a37'})

    if not rows:
        return html.Div('Uploaded msstats.csv is empty.', style={'color': '#b02a37'})

    return html.Div([
        html.Div(f'Showing top {max_rows} rows of {filename}', style={'fontWeight': '600', 'marginBottom': '8px'}),
        dash_table.DataTable(
            columns=[{'name': column, 'id': column} for column in columns],
            data=rows,
            page_size=max_rows,
            style_table={'overflowX': 'auto'},
            style_cell={'textAlign': 'left', 'fontSize': '12px', 'padding': '8px'},
            style_header={'fontWeight': 'bold', 'backgroundColor': '#f8f9fa'}
        )
    ])


def load_unique_column_values(file_path, column_name):
    with open(file_path, 'r', encoding='utf-8-sig', newline='') as file_handle:
        reader = csv.DictReader(file_handle)
        columns = reader.fieldnames or []
        if column_name not in columns:
            return None

        unique_values = set()
        for row in reader:
            value = str(row.get(column_name, '') or '').strip()
            if value:
                unique_values.add(value)

    return sorted(unique_values)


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
                    html.Div(id='dda-upload-preview', style={'marginTop': '12px'})
                ]),
                dcc.Store(id='dda-upload-temp-file')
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
                    dcc.Store(id='dda-result-path'),
                    dcc.Store(id='dda-task-id'),
                    dcc.Interval(id='dda-progress-interval', interval=1000, n_intervals=0, disabled=True),
                    dcc.Download(id='dda-download-result')
                ])
            ]), width=12)
        ], className='g-3 mb-4')
    ])
]


@callback(
    Output('dda-upload-preview', 'children'),
    Output('dda-upload-temp-file', 'data'),
    Input('upload-data-dda-placeholder', 'contents'),
    State('upload-data-dda-placeholder', 'filename'),
    State('dda-upload-temp-file', 'data')
)
def preview_msstats_upload(contents, filename, existing_upload_info):
    if contents is None:
        return html.Div('No file uploaded yet.', style={'color': '#666'}), None

    cleanup_temp_dir((existing_upload_info or {}).get('temp_dir'))

    upload_info, input_path, error_message = write_uploaded_msstats_to_temp(contents, filename)
    if error_message:
        return html.Div(error_message, style={'color': '#b02a37'}), None

    try:
        preview = build_csv_preview(input_path, filename)
    except Exception as exc:
        return html.Div(f'Error reading uploaded CSV: {str(exc)}', style={'color': '#b02a37'}), None

    return preview, upload_info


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
    Input('dda-upload-temp-file', 'data'),
    Input('dda-normalization-method', 'value'),
    Input('dda-standards-type', 'value')
)
def update_standards_selection(upload_info, normalization_method, standards_type):
    if normalization_method != 'global_standards':
        return [], 'Select standards', ''

    if not upload_info or not upload_info.get('input_path'):
        return [], 'Upload msstats.csv to load standards', 'Please upload a file named msstats.csv.'

    try:
        input_path = upload_info['input_path']
        source_col = 'ProteinName' if standards_type == 'proteins' else 'PeptideSequence'
        unique_values = load_unique_column_values(input_path, source_col)
    except Exception as exc:
        return [], 'Unable to read msstats.csv', f'Error reading uploaded CSV: {str(exc)}'

    if unique_values is None:
        return [], f"Column '{source_col}' not found", f"Required column '{source_col}' was not found in msstats.csv."

    options = [{'label': v, 'value': v} for v in unique_values]

    label = 'proteins' if standards_type == 'proteins' else 'peptides'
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
    State('dda-upload-temp-file', 'data'),
    State('upload-data-dda-placeholder', 'filename'),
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
    upload_info,
    filename,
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

        if not upload_info or not upload_info.get('input_path') or not filename or str(filename).lower() != 'msstats.csv':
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

        input_path = upload_info['input_path']
        temp_dir = upload_info['temp_dir']
        if not os.path.exists(input_path):
            return (
                html.Div('Uploaded msstats.csv is no longer available. Please upload it again.', style={'color': '#b02a37'}),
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

        try:
            stdout_path = os.path.join(temp_dir, 'dda_stdout.log')
            stderr_path = os.path.join(temp_dir, 'dda_stderr.log')
            stdout_handle = open(stdout_path, 'w', encoding='utf-8')
            stderr_handle = open(stderr_path, 'w', encoding='utf-8')
            process = subprocess.Popen(cmd, stdout=stdout_handle, stderr=stderr_handle, text=True)
        except Exception as e:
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

        for handle_name in ('stdout_handle', 'stderr_handle'):
            handle = task.get(handle_name)
            if handle and not handle.closed:
                handle.close()

        output_path = task['output_path']
        PROCESS_TASKS.pop(task_id, None)

        if return_code != 0:
            stderr_output = read_log_tail(task.get('stderr_path'))
            err = stderr_output or 'Unknown R processing error.'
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
