import base64
import dash
import io
from dash import Dash, html, dash_table, dcc, callback, Output, Input, State
from dash.exceptions import PreventUpdate
import dash_mantine_components as dmc
from dash_iconify import DashIconify
from faicons import icon_svg
import plotly.graph_objects as go
import numpy as np
import os
import asyncio
import subprocess
import glob
import re
import pandas as pd
import plotly.express as px
import dash_bootstrap_components as dbc
from itables.dash import ITable
from sklearn.decomposition import PCA
from sklearn.manifold import TSNE
from sklearn.preprocessing import StandardScaler
import umap

# Incorporate data
dash.register_page(__name__)

def _build_navbar():
    return html.Nav(className='navbar navbar-expand-md navbar-default', children=[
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
                        html.A(className='nav-link active', href='explore', children=[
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
                        html.A(className='nav-link', href='dda', children=[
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
    ])


def _build_dia_explore_tab():
    return html.Div(className='container', children=[
        dbc.Row([
                    # Upload Data Card
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Upload Data"),
                        dbc.CardBody([
                        dcc.Upload(
                                    id='upload-data',
                                    children=html.Div([
                                        "Please upload the DIA-NN Results:\n"
                                        "1. report.tsv or report.parquet\n"
                                        "2. report.unique_genes_matrix.tsv\n"
                                        "3. Annotation.csv\n"
                                        "Drag and Drop or ",
                                        html.A('Select Files')
                                    ],style={'whiteSpace': 'pre-line'},),
                                    style={
                                        'width': '100%',
                                        'height': '100%',
                                        'lineHeight': '60px',
                                        'borderWidth': '1px',
                                        'borderStyle': 'dashed',
                                        'borderRadius': '5px',
                                        'textAlign': 'center'
                                    },
                                    multiple=True
                                ),
                                html.Div(id='output-data-upload'),
                        ])
                    ]), width=4),
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Summary of Experimental Design"),
                        dbc.CardBody([
                            html.Div(id='experimental-design-summary')
                        ])
                    ]), width=4),
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Summary of Dataset"),
                        dbc.CardBody([
                            html.Div(id='dataset-summary')
                        ])
                    ]), width=4),
                ], className='g-3 mb-4'),
        dbc.Row([
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Overall Intensity Distribution (Log2 Transformed)"),
                        dbc.CardBody([
                            html.Div(
                                "Please upload report.unique_genes_matrix.tsv for visualization",
                                id='overall-intensity-message',
                                style={'fontSize': '14px', 'color': '#666', 'fontWeight': '500', 'marginBottom': '10px'}
                            ),
                            dcc.Graph(
                                id='overall-intensity-boxplot',
                                style={'height': '420px', 'width': '100%', 'display': 'none'},
                                config={'responsive': True}
                            )
                        ])
                    ]), width=12),
                ], className='g-3 mb-4'),
        dbc.Row([
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Specific Protein Profiling Plot (Peptide Level)"),
                        dbc.CardBody([
                            html.Label("Select Protein:", style={'fontWeight': 'bold', 'marginBottom': '8px'}),
                            dcc.Dropdown(
                                id='specific-protein-selector',
                                options=[],
                                value=None,
                                clearable=False,
                                searchable=True,
                                style={'marginBottom': '10px'}
                            ),
                            dcc.Checklist(
                                id='show-protein-intensities',
                                options=[{'label': ' Show protein-level intensities', 'value': 'show'}],
                                value=[],
                                style={'marginBottom': '10px'}
                            ),
                            html.Div(
                                "Please upload report.parquet for specific protein profiling",
                                id='specific-protein-message',
                                style={'fontSize': '14px', 'color': '#666', 'fontWeight': '500', 'marginBottom': '10px'}
                            ),
                            dcc.Graph(
                                id='specific-protein-scatter',
                                style={'height': '500px', 'width': '100%', 'display': 'none'},
                                config={'responsive': True}
                            )
                        ])
                    ]), width=12),
                ], className='g-3 mb-4'),
        dbc.Row([
                    # report.stats.tsv Summary
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Report Stats Overview"),
                        dbc.CardBody([
                            html.Div(
                                "Please upload report.tsv or report.parquet for visualization",
                                id='report-stats-message',
                                style={'fontSize': '14px', 'color': '#666', 'fontWeight': '500', 'marginBottom': '10px'}
                            ),
                            dbc.Row(
                                id='report-stats-plots-row',
                                style={'display': 'none'},
                                children=[
                                    dbc.Col(dcc.Graph(id='precursors_bar_plot', style={'height': '500px', 'width': '100%'}, config={'responsive': True}), width=12),
                                    dbc.Col(dcc.Graph(id='proteins_bar_plot', style={'height': '500px', 'width': '100%'}, config={'responsive': True}), width=12),
                                ]
                            )
                        ], style={'overflow': 'hidden'})
                    ]), width=12),
                ], className='g-3 mb-4'),
        dbc.Row([
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Overall Protein Measurement Coverage Summary"),
                        dbc.CardBody([
                            html.Div(
                                "Please upload report.unique_genes_matrix.tsv for coverage summary",
                                id='bait-coverage-message',
                                style={'fontSize': '14px', 'color': '#666', 'fontWeight': '500', 'marginBottom': '10px'}
                            ),
                            dbc.Row(
                                id='bait-coverage-plots-row',
                                style={'display': 'none'},
                                children=[
                                    dbc.Col(
                                        dcc.Graph(id='bait-coverage-plot', style={'height': '500px', 'width': '100%'}, config={'responsive': True}),
                                        width=12
                                    )
                                ]
                            )
                        ])
                    ]), width=12),
                ], className='g-3 mb-4'),
        dbc.Row([
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Dimensionality Reduction Method"),
                        dbc.CardBody([
                            html.Label("Select Method:", style={'fontWeight': 'bold', 'marginBottom': '10px'}),
                            dbc.RadioItems(
                                id='method-selector',
                                options=[
                                    {'label': 'PCA', 'value': 'pca'},
                                    {'label': 'tSNE', 'value': 'tsne'},
                                    {'label': 'UMAP', 'value': 'umap'}
                                ],
                                value='pca',
                                inline=True,
                                className='mb-3'
                            ),
                            html.Div("Choose a method, then click Run Analysis.", style={'fontSize': '12px', 'color': '#666'}),
                            dbc.Button(
                                "Run Analysis",
                                id='run-analysis-button',
                                color='primary',
                                size='lg',
                                className='mt-3',
                                style={'width': '100%'}
                            )
                        ])
                    ]), width=4),
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Dimensionality Reduction Analysis"),
                        dbc.CardBody([
                            dcc.Graph(
                                id="pca_plot",
                                style={'height': '520px', 'width': '100%'},
                                config={
                                    'responsive': True,
                                    'displaylogo': False,
                                    'toImageButtonOptions': {
                                        'format': 'png',
                                        'filename': 'dimensionality_reduction',
                                        'height': 1800,
                                        'width': 2400,
                                        'scale': 2
                                    }
                                }
                            )
                        ])
                    ]), width=8),
                ], className='g-3 mb-4')
    ])


def _build_placeholder_card(title, message):
    return dbc.Card([
        dbc.CardHeader(title),
        dbc.CardBody([
            html.Div(message, style={'color': '#666', 'fontWeight': '500'})
        ])
    ])


def _build_dda_explore_tab():
    return html.Div(className='container', children=[
        dbc.Row([
            dbc.Col(dbc.Card([
                dbc.CardHeader('Upload Data'),
                dbc.CardBody([
                    dcc.Upload(
                        id='upload-data-dda-explore',
                        children=html.Div([
                            'Please upload the DDA Results:\n'
                            '1. msstats.csv\n'
                            '2. PRIME_format_output.csv\n'
                            '3. Annotation.csv\n'
                            'Drag and Drop or ',
                            html.A('Select Files')
                        ], style={'whiteSpace': 'pre-line'}),
                        style={
                            'width': '100%',
                            'height': '100%',
                            'lineHeight': '60px',
                            'borderWidth': '1px',
                            'borderStyle': 'dashed',
                            'borderRadius': '5px',
                            'textAlign': 'center'
                        },
                        multiple=True
                    ),
                    html.Div(
                        'No DDA files uploaded yet.',
                        id='dda-explore-upload-output',
                        style={'marginTop': '12px', 'color': '#666'}
                    ),
                ])
            ]), width=4),
            dbc.Col(dbc.Card([
                dbc.CardHeader('Summary of Experimental Design'),
                dbc.CardBody([
                    html.Div('No DDA data loaded yet.', id='dda-experimental-design-summary', style={'color': '#666'})
                ])
            ]), width=4),
            dbc.Col(dbc.Card([
                dbc.CardHeader('Summary of Dataset'),
                dbc.CardBody([
                    html.Div('No DDA data loaded yet.', id='dda-dataset-summary', style={'color': '#666'})
                ])
            ]), width=4),
        ], className='g-3 mb-4'),
        dbc.Row([
            dbc.Col(dbc.Card([
                dbc.CardHeader('Overall Intensity Distribution (Log2 Transformed)'),
                dbc.CardBody([
                    html.Div(
                        'Please upload PRIME_format_output.csv for visualization',
                        id='dda-overall-intensity-message',
                        style={'fontSize': '14px', 'color': '#666', 'fontWeight': '500', 'marginBottom': '10px'}
                    ),
                    dcc.Graph(
                        id='dda-overall-intensity-boxplot',
                        style={'height': '420px', 'width': '100%', 'display': 'none'},
                        config={'responsive': True}
                    )
                ])
            ]), width=12),
        ], className='g-3 mb-4'),
        dbc.Row([
            dbc.Col(dbc.Card([
                dbc.CardHeader('Specific Protein Profiling Plot (Peptide Level)'),
                dbc.CardBody([
                    html.Label('Select Protein:', style={'fontWeight': 'bold', 'marginBottom': '8px'}),
                    dcc.Dropdown(
                        id='dda-specific-protein-selector',
                        options=[],
                        value=None,
                        clearable=False,
                        searchable=True,
                        style={'marginBottom': '10px'}
                    ),
                    dcc.Checklist(
                        id='dda-show-protein-intensities',
                        options=[{'label': ' Show protein-level intensities', 'value': 'show'}],
                        value=[],
                        style={'marginBottom': '10px'}
                    ),
                    html.Div(
                        'Please upload msstats.csv for specific protein profiling',
                        id='dda-specific-protein-message',
                        style={'fontSize': '14px', 'color': '#666', 'fontWeight': '500', 'marginBottom': '10px'}
                    ),
                    dcc.Graph(
                        id='dda-specific-protein-scatter',
                        style={'height': '500px', 'width': '100%', 'display': 'none'},
                        config={'responsive': True}
                    )
                ])
            ]), width=12),
        ], className='g-3 mb-4'),
        dbc.Row([
            dbc.Col(dbc.Card([
                dbc.CardHeader('Report Stats Overview'),
                dbc.CardBody([
                    html.Div(
                        'Please upload msstats.csv or PRIME_format_output.csv for visualization',
                        id='dda-report-stats-message',
                        style={'fontSize': '14px', 'color': '#666', 'fontWeight': '500', 'marginBottom': '10px'}
                    ),
                    dbc.Row(
                        id='dda-report-stats-plots-row',
                        style={'display': 'none'},
                        children=[
                            dbc.Col(dcc.Graph(id='dda-precursors-bar-plot', style={'height': '500px', 'width': '100%'}, config={'responsive': True}), width=12),
                            dbc.Col(dcc.Graph(id='dda-proteins-bar-plot', style={'height': '500px', 'width': '100%'}, config={'responsive': True}), width=12),
                        ]
                    )
                ], style={'overflow': 'hidden'})
            ]), width=12),
        ], className='g-3 mb-4'),
        dbc.Row([
            dbc.Col(dbc.Card([
                dbc.CardHeader('Overall Protein Measurement Coverage Summary'),
                dbc.CardBody([
                    html.Div(
                        'Please upload PRIME_format_output.csv for coverage summary',
                        id='dda-bait-coverage-message',
                        style={'fontSize': '14px', 'color': '#666', 'fontWeight': '500', 'marginBottom': '10px'}
                    ),
                    dbc.Row(
                        id='dda-bait-coverage-plots-row',
                        style={'display': 'none'},
                        children=[
                            dbc.Col(
                                dcc.Graph(id='dda-bait-coverage-plot', style={'height': '500px', 'width': '100%'}, config={'responsive': True}),
                                width=12
                            )
                        ]
                    )
                ])
            ]), width=12),
        ], className='g-3 mb-4'),
        dbc.Row([
            dbc.Col(dbc.Card([
                dbc.CardHeader('Dimensionality Reduction Method'),
                dbc.CardBody([
                    html.Label('Select Method:', style={'fontWeight': 'bold', 'marginBottom': '10px'}),
                    dbc.RadioItems(
                        id='dda-method-selector',
                        options=[
                            {'label': 'PCA', 'value': 'pca'},
                            {'label': 'tSNE', 'value': 'tsne'},
                            {'label': 'UMAP', 'value': 'umap'}
                        ],
                        value='pca',
                        inline=True,
                        className='mb-3'
                    ),
                    html.Div('Choose a method, then click Run Analysis.', style={'fontSize': '12px', 'color': '#666'}),
                    dbc.Button(
                        'Run Analysis',
                        id='dda-run-analysis-button',
                        color='primary',
                        size='lg',
                        className='mt-3',
                        style={'width': '100%'}
                    )
                ])
            ]), width=4),
            dbc.Col(dbc.Card([
                dbc.CardHeader('Dimensionality Reduction Analysis'),
                dbc.CardBody([
                    dcc.Graph(
                        id='dda-pca-plot',
                        style={'height': '520px', 'width': '100%'},
                        config={
                            'responsive': True,
                            'displaylogo': False,
                            'toImageButtonOptions': {
                                'format': 'png',
                                'filename': 'dda_dimensionality_reduction',
                                'height': 1800,
                                'width': 2400,
                                'scale': 2
                            }
                        }
                    )
                ])
            ]), width=8),
        ], className='g-3 mb-4')
    ])


layout = [
    _build_navbar(),
    html.Div(className='container', children=[
        dcc.Tabs(
            id='explore-tabs',
            value='dia-data-explore',
            children=[
                dcc.Tab(label='DIA data explore', value='dia-data-explore', children=_build_dia_explore_tab()),
                dcc.Tab(label='DDA data explore', value='dda-data-explore', children=_build_dda_explore_tab()),
            ]
        )
    ])
]


def parse_contents(contents, filename):
    content_type, content_string = contents.split(',')
    try:
        if 'report.unique_genes_matrix.tsv' in filename :
            message = 'Unique Genes Matrix File Uploaded'
        elif (
            'report.stats.tsv' in filename.lower()
            or filename.lower() == 'report.tsv'
            or filename.lower().endswith('report.parquet')
        ):
            message = 'Report File Uploaded'
        elif 'Annotation.csv' in filename or 'annotation.csv' in filename:
            message = 'Annotation File Uploaded'
        else:
            message = 'Please check the files you uploaded'
    except Exception as e:
        print(e)
        return html.Div([
            'There was an error processing this file.'
        ])

    return html.Div([
        html.H5(message)
    ])


def checkbox_table(contents, filename):
    if contents is None:
        return html.Div("No file uploaded or no columns found.")
    elif (
        filename.lower() == 'report.tsv'
        or filename.lower().endswith('report.parquet')
        or filename.lower() == 'report.stats.tsv'
        or 'report.stats.tsv' in filename.lower()
    ):
        try:
            content_type, content_string = contents.split(',')
            decoded = base64.b64decode(content_string)
            if filename.lower().endswith('.parquet'):
                report_df = pd.read_parquet(io.BytesIO(decoded))
            else:
                report_df = pd.read_csv(io.StringIO(decoded.decode('utf-8')), sep='\t')
            return dash_table.DataTable(
                columns=[{'name': col, 'id': col} for col in report_df.columns],
                data=report_df.head(500).to_dict('records'),
                page_size=15,
                sort_action='native',
                filter_action='native',
                style_cell={'textAlign': 'left', 'padding': '8px', 'fontSize': '12px', 'maxWidth': '220px', 'whiteSpace': 'normal'},
                style_header={'fontWeight': 'bold', 'backgroundColor': '#f8f9fa'},
                style_table={'overflowX': 'auto'}
            )
        except Exception as e:
            return html.Div(f"Error parsing file: {str(e)}")

    return html.Div("Please upload report.tsv or report.parquet to preview the report file.", style={'color': '#666'})


def _decode_upload_content(content):
    if content is None:
        return None

    if isinstance(content, bytes):
        return content

    if not isinstance(content, str) or content.strip() == '':
        return None

    # Dash Upload normally sends data URLs: data:<mime>;base64,<payload>
    payload = content.split(',', 1)[1] if ',' in content else content
    try:
        return base64.b64decode(payload)
    except Exception:
        # Fallback for edge cases where content is plain text rather than base64 payload.
        if '\t' in payload or '\n' in payload:
            return payload.encode('utf-8')
        return None


def _get_dda_uploaded_files(contents, filenames):
    if contents is None or filenames is None:
        return None

    if isinstance(contents, str):
        contents = [contents]
        filenames = [filenames]

    file_map = {
        'annotation': None,
        'msstats': None,
        'prime': None
    }

    for content, filename in zip(contents, filenames):
        base_name = os.path.basename(str(filename)).lower().strip()
        if 'annotation' in base_name and base_name.endswith('.csv'):
            file_map['annotation'] = (content, str(filename))
        elif base_name == 'msstats.csv':
            file_map['msstats'] = (content, str(filename))
        elif base_name == 'prime_format_output.csv' or 'prime_format_output' in base_name:
            file_map['prime'] = (content, str(filename))

    missing = [
        required_name
        for required_name, key in [
            ('Annotation.csv', 'annotation'),
            ('msstats.csv', 'msstats'),
            ('PRIME_format_output.csv', 'prime')
        ]
        if file_map[key] is None
    ]

    file_map['missing'] = missing
    return file_map


def _read_uploaded_csv(upload_content, upload_filename):
    decoded = _decode_upload_content(upload_content)
    if decoded is None:
        raise ValueError(f"{upload_filename} content is empty or invalid")
    return pd.read_csv(io.StringIO(decoded.decode('utf-8')))


@callback(
    Output('dda-explore-upload-output', 'children'),
    Input('upload-data-dda-explore', 'contents'),
    State('upload-data-dda-explore', 'filename')
)
def update_dda_upload_status(contents, filenames):
    if contents is None or filenames is None:
        return "No DDA files uploaded yet."

    file_map = _get_dda_uploaded_files(contents, filenames)
    if file_map is None:
        return "No DDA files uploaded yet."

    if file_map['missing']:
        return (
            "Waiting for required files: "
            + ", ".join(file_map['missing'])
        )

    return "All required DDA files uploaded. Summaries are ready."


@callback(
    Output('dda-experimental-design-summary', 'children'),
    Input('upload-data-dda-explore', 'contents'),
    State('upload-data-dda-explore', 'filename')
)
def update_dda_experimental_design_summary(contents, filenames):
    if contents is None or filenames is None:
        return html.Div("Please upload msstats.csv, PRIME_format_output.csv, and Annotation.csv", style={'color': '#666'})

    file_map = _get_dda_uploaded_files(contents, filenames)
    if file_map is None or file_map['missing']:
        missing = file_map['missing'] if file_map is not None else ['Annotation.csv', 'msstats.csv', 'PRIME_format_output.csv']
        return html.Div(
            "Please upload all required files: " + ", ".join(missing),
            style={'color': '#666'}
        )

    annotation_content, annotation_filename = file_map['annotation']

    try:
        ann_df = _read_uploaded_csv(annotation_content, annotation_filename)
        if ann_df.empty:
            return html.Div("Annotation file is empty", style={'color': '#b02a37'})

        run_col = 'Runs' if 'Runs' in ann_df.columns else ann_df.columns[0]
        run_series = ann_df[run_col].astype(str).str.strip()
        run_series = run_series[run_series != '']

        if run_series.empty:
            return html.Div("No run labels found in Annotation.csv", style={'color': '#b02a37'})

        condition_series = run_series.str.split('_', n=1).str[0].str.split('-', n=1).str[-1]
        condition_series = condition_series.str.replace(r'_R\d+.*$', '', regex=True).str.strip()
        condition_count = int(condition_series[condition_series != ''].nunique())

        bio_rep = pd.to_numeric(run_series.str.extract(r'_R(\d+)')[0], errors='coerce')
        biological_replicates = int(bio_rep.max()) if bio_rep.notna().any() else 0

        technical_prefix = run_series.str.split('_R').str[0].str.strip()
        technical_replicates = int(technical_prefix[technical_prefix != ''].nunique())

        ms_runs = int(ann_df.shape[0])

        return html.Div([
            html.P(f"Number of conditions: {condition_count}", style={'marginBottom': '6px'}),
            html.P(f"Biological replicates: {biological_replicates}", style={'marginBottom': '6px'}),
            html.P(f"Technical replicates: {technical_replicates}", style={'marginBottom': '6px'}),
            html.P(f"Number of MS runs: {ms_runs}", style={'marginBottom': '0'})
        ])
    except Exception as e:
        return html.Div(f"Error parsing Annotation.csv: {str(e)}", style={'color': '#b02a37'})


@callback(
    Output('dda-dataset-summary', 'children'),
    Input('upload-data-dda-explore', 'contents'),
    State('upload-data-dda-explore', 'filename')
)
def update_dda_dataset_summary(contents, filenames):
    if contents is None or filenames is None:
        return html.Div("Please upload msstats.csv, PRIME_format_output.csv, and Annotation.csv", style={'color': '#666'})

    file_map = _get_dda_uploaded_files(contents, filenames)
    if file_map is None or file_map['missing']:
        missing = file_map['missing'] if file_map is not None else ['Annotation.csv', 'msstats.csv', 'PRIME_format_output.csv']
        return html.Div(
            "Please upload all required files: " + ", ".join(missing),
            style={'color': '#666'}
        )

    try:
        msstats_content, msstats_filename = file_map['msstats']
        prime_content, prime_filename = file_map['prime']

        msstats_df = _read_uploaded_csv(msstats_content, msstats_filename)
        prime_df = _read_uploaded_csv(prime_content, prime_filename)

        if msstats_df.empty and prime_df.empty:
            return html.Div("msstats.csv and PRIME_format_output.csv are empty", style={'color': '#b02a37'})

        protein_candidates = [
            'Protein IDs', 'Protein.Ids', 'Protein.Group', 'Protein.Groups',
            'ProteinName', 'Protein', 'Genes', 'Gene.Names'
        ]
        precursor_candidates = [
            'Precursor Id', 'Precursor.Id', 'Precursor', 'PrecursorId',
            'PeptideSequence', 'Peptide', 'Modified.Sequence', 'Sequence'
        ]
        intensity_candidates = [
            'Intensity', 'Abundance', 'area', 'Area',
            'LogIntensities', 'MaxLFQ.Intensity', 'PG.MaxLFQ'
        ]

        def _first_col(df, candidates):
            return next((c for c in candidates if c in df.columns), None)

        protein_col = _first_col(prime_df, protein_candidates) or _first_col(msstats_df, protein_candidates)
        precursor_col = _first_col(prime_df, precursor_candidates) or _first_col(msstats_df, precursor_candidates)
        intensity_col = _first_col(prime_df, intensity_candidates) or _first_col(msstats_df, intensity_candidates)

        unique_proteins = None
        if protein_col is not None:
            protein_source = prime_df if protein_col in prime_df.columns else msstats_df
            unique_proteins = int(
                protein_source[protein_col]
                .astype(str)
                .str.strip()
                .replace('', np.nan)
                .dropna()
                .nunique()
            )

        unique_precursors = None
        if precursor_col is not None:
            precursor_source = prime_df if precursor_col in prime_df.columns else msstats_df
            unique_precursors = int(
                precursor_source[precursor_col]
                .astype(str)
                .str.strip()
                .replace('', np.nan)
                .dropna()
                .nunique()
            )

        feature_count = int(prime_df.shape[0])

        intensity_text = 'No valid numeric intensity values'
        if intensity_col is not None:
            intensity_source = prime_df if intensity_col in prime_df.columns else msstats_df
            intensity_series = pd.to_numeric(intensity_source[intensity_col], errors='coerce').dropna()
            if not intensity_series.empty:
                intensity_text = f"{float(intensity_series.min()):,.3f} to {float(intensity_series.max()):,.3f}"

        missing_metrics = []
        if unique_proteins is None:
            missing_metrics.append('protein identifiers')
        if unique_precursors is None:
            missing_metrics.append('peptide/precursor identifiers')

        dataset_children = [
            html.P(
                f"Number of proteins: {unique_proteins if unique_proteins is not None else 'Not found'}",
                style={'marginBottom': '6px'}
            ),
            html.P(
                f"Number of precursor: {unique_precursors if unique_precursors is not None else 'Not found'}",
                style={'marginBottom': '6px'}
            ),
            html.P(f"Number of features: {feature_count}", style={'marginBottom': '6px'}),
            html.P(f"Intensity range: {intensity_text}", style={'marginBottom': '0'})
        ]

        if missing_metrics:
            dataset_children.append(
                html.P(
                    "Could not find columns for " + ", ".join(missing_metrics),
                    style={'marginTop': '8px', 'marginBottom': '0', 'color': '#666', 'fontSize': '12px'}
                )
            )

        return html.Div(dataset_children)
    except Exception as e:
        return html.Div(f"Error parsing DDA files: {str(e)}", style={'color': '#b02a37'})


@callback(
    [
        Output('dda-overall-intensity-boxplot', 'figure'),
        Output('dda-overall-intensity-message', 'children'),
        Output('dda-overall-intensity-boxplot', 'style')
    ],
    Input('upload-data-dda-explore', 'contents'),
    State('upload-data-dda-explore', 'filename')
)
def update_dda_overall_intensity_boxplot(contents, filenames):
    empty_fig = go.Figure()
    empty_fig.update_layout(template='plotly_white', margin=dict(l=30, r=20, t=40, b=30))
    hidden_style = {'height': '420px', 'width': '100%', 'display': 'none'}
    shown_style = {'height': '420px', 'width': '100%', 'display': 'block'}

    if contents is None or filenames is None:
        return empty_fig, 'Please upload PRIME_format_output.csv for visualization', hidden_style

    file_map = _get_dda_uploaded_files(contents, filenames)
    if file_map is None or file_map['prime'] is None:
        return empty_fig, 'Please upload PRIME_format_output.csv for visualization', hidden_style

    try:
        prime_content, prime_filename = file_map['prime']
        prime_df = _read_uploaded_csv(prime_content, prime_filename)
        if prime_df.empty:
            return empty_fig, 'PRIME_format_output.csv is empty', hidden_style

        run_candidates = ['Run', 'Runs', 'File.Name', 'FileName', 'Run.Name', 'Name', 'Sample', 'Sample.Name']
        intensity_candidates = ['Intensity', 'Abundance', 'area', 'Area', 'MaxLFQ.Intensity', 'PG.MaxLFQ', 'LogIntensities']

        run_col = next((c for c in run_candidates if c in prime_df.columns), None)
        intensity_col = next((c for c in intensity_candidates if c in prime_df.columns), None)

        # Support both long format (Run + Intensity columns) and wide matrix-like format.
        if run_col is not None and intensity_col is not None:
            long_df = prime_df[[run_col, intensity_col]].copy()
            long_df.columns = ['Run', 'Intensity']
        else:
            df_numeric = prime_df.apply(pd.to_numeric, errors='coerce')
            numeric_cols = [c for c in df_numeric.columns if df_numeric[c].notna().any()]
            if not numeric_cols:
                return empty_fig, 'No numeric intensity values found in PRIME_format_output.csv', hidden_style

            long_df = df_numeric[numeric_cols].melt(var_name='Run', value_name='Intensity')

        long_df['Intensity'] = pd.to_numeric(long_df['Intensity'], errors='coerce')
        long_df = long_df.dropna(subset=['Intensity'])
        if long_df.empty:
            return empty_fig, 'No numeric intensity values found in PRIME_format_output.csv', hidden_style

        # Keep the same display convention as DIA: log2(x + 1) on non-negative values.
        long_df = long_df[long_df['Intensity'] >= 0]
        if long_df.empty:
            return empty_fig, 'No valid non-negative intensity values found for log2 transformation', hidden_style

        long_df['DisplayValue'] = np.log2(long_df['Intensity'] + 1)

        def _norm_run(v):
            s = str(v).strip().split('\\')[-1]
            if s.lower().endswith('.d'):
                s = s[:-2]
            match = re.match(r'^(.*?_R\d+)', s)
            if match is not None:
                s = match.group(1)
            return s

        long_df['Run'] = long_df['Run'].astype(str).map(_norm_run).str.replace('\\', '', regex=False).str.strip()

        # If annotation exists, map run labels to annotation Runs values.
        if file_map.get('annotation') is not None:
            try:
                annotation_content, annotation_filename = file_map['annotation']
                ann_df = _read_uploaded_csv(annotation_content, annotation_filename)
                if not ann_df.empty and 'Runs' in ann_df.columns:
                    sample_col = None
                    run_keys = pd.Series(long_df['Run'].unique())
                    for col in ann_df.columns:
                        if col == 'Runs':
                            continue
                        if ann_df[col].astype(str).map(_norm_run).isin(run_keys).any():
                            sample_col = col
                            break

                    if sample_col is None:
                        sample_col = ann_df.columns[0]

                    ann_map = dict(zip(ann_df[sample_col].astype(str).map(_norm_run), ann_df['Runs'].astype(str)))
                    long_df['Run'] = long_df['Run'].map(ann_map).fillna(long_df['Run'])
            except Exception:
                pass

        long_df['BaitProtein'] = long_df['Run'].astype(str).str.split('_R').str[0]

        fig = px.box(
            long_df,
            x='Run',
            y='DisplayValue',
            color='BaitProtein',
            points=False,
            title=''
        )
        fig.update_traces(
            customdata=long_df[['Intensity']].to_numpy(),
            hovertemplate='Run: %{x}<br>Original intensity: %{customdata[0]:,.3f}<br>Log2(Intensities): %{y:.3f}<extra></extra>'
        )
        fig.update_layout(
            template='plotly_white',
            xaxis_title='Run',
            yaxis_title='Log2(Intensities)',
            legend_title='Bait Protein',
            margin=dict(l=40, r=20, t=60, b=90),
            xaxis_tickangle=-30
        )

        return fig, '', shown_style
    except Exception as e:
        return empty_fig, f"Error parsing PRIME_format_output.csv: {str(e)}", hidden_style


@callback(
    [
        Output('dda-specific-protein-scatter', 'figure'),
        Output('dda-specific-protein-message', 'children'),
        Output('dda-specific-protein-scatter', 'style'),
        Output('dda-specific-protein-selector', 'options')
    ],
    Input('upload-data-dda-explore', 'contents'),
    Input('dda-specific-protein-selector', 'value'),
    Input('dda-show-protein-intensities', 'value'),
    State('upload-data-dda-explore', 'filename')
)
def update_dda_specific_protein_scatter(contents, selected_protein, show_intensities, filenames):
    empty_fig = go.Figure()
    empty_fig.update_layout(template='plotly_white', margin=dict(l=30, r=20, t=40, b=30))
    hidden_style = {'height': '500px', 'width': '100%', 'display': 'none'}
    shown_style = {'height': '500px', 'width': '100%', 'display': 'block'}
    default_options = []

    if contents is None or filenames is None:
        return empty_fig, 'Please upload msstats.csv for specific protein profiling', hidden_style, default_options

    file_map = _get_dda_uploaded_files(contents, filenames)
    if file_map is None or file_map['msstats'] is None:
        return empty_fig, 'Please upload msstats.csv for specific protein profiling', hidden_style, default_options

    try:
        msstats_content, msstats_filename = file_map['msstats']
        msstats_df = _read_uploaded_csv(msstats_content, msstats_filename)
        if msstats_df.empty:
            return empty_fig, 'msstats.csv is empty', hidden_style, default_options

        protein_col = 'ProteinName' if 'ProteinName' in msstats_df.columns else None
        peptide_col = 'PeptideSequence' if 'PeptideSequence' in msstats_df.columns else None
        charge_col = 'PrecursorCharge' if 'PrecursorCharge' in msstats_df.columns else None

        run_col = next((c for c in ['Run', 'Runs', 'File.Name', 'FileName', 'Run.Name', 'Name'] if c in msstats_df.columns), None)
        intensity_col = next((c for c in ['Intensity', 'Abundance', 'LogIntensities', 'Area', 'area'] if c in msstats_df.columns), None)
        protein_intensity_col = next(
            (
                c for c in [
                    'ProteinIntensity', 'Protein.Intensity', 'Protein.Abundance',
                    'MaxLFQ.Intensity', 'PG.MaxLFQ', 'ProteinQuantity'
                ]
                if c in msstats_df.columns and c != intensity_col
            ),
            None
        )

        missing_cols = []
        if protein_col is None:
            missing_cols.append('ProteinName')
        if peptide_col is None:
            missing_cols.append('PeptideSequence')
        if charge_col is None:
            missing_cols.append('PrecursorCharge')
        if run_col is None:
            missing_cols.append('Run')
        if intensity_col is None:
            missing_cols.append('Intensity')

        if missing_cols:
            return (
                empty_fig,
                f"Missing required columns in msstats.csv: {', '.join(missing_cols)}",
                hidden_style,
                default_options
            )

        cols_to_use = [protein_col, peptide_col, charge_col, run_col, intensity_col]
        if protein_intensity_col is not None:
            cols_to_use.append(protein_intensity_col)

        plot_df = msstats_df[cols_to_use].copy()
        plot_df[intensity_col] = pd.to_numeric(plot_df[intensity_col], errors='coerce')
        if protein_intensity_col is not None:
            plot_df[protein_intensity_col] = pd.to_numeric(plot_df[protein_intensity_col], errors='coerce')
        plot_df = plot_df.dropna(subset=[intensity_col])
        if plot_df.empty:
            return empty_fig, 'No valid numeric intensity values found in msstats.csv', hidden_style, default_options

        plot_df['ProteinLabel'] = plot_df[protein_col].astype(str).str.strip()
        protein_values = sorted([p for p in plot_df['ProteinLabel'].unique() if p not in ['', 'nan', 'None']])
        protein_options = [{'label': p, 'value': p} for p in protein_values]
        if not protein_options:
            return empty_fig, 'No valid ProteinName values found in msstats.csv', hidden_style, default_options

        option_values = [o['value'] for o in protein_options]
        current_protein = selected_protein if selected_protein in option_values else option_values[0]
        plot_df = plot_df[plot_df['ProteinLabel'] == current_protein].copy()
        if plot_df.empty:
            return empty_fig, f'No values found for selected protein: {current_protein}', hidden_style, protein_options

        # Precursor label: PeptideSequence + PrecursorCharge
        plot_df['Precursor.Info'] = (
            plot_df[peptide_col].astype(str).str.strip()
            + ' (Z=' + plot_df[charge_col].astype(str).str.strip() + ')'
        )

        def _norm_run(v):
            s = str(v).strip().split('\\')[-1]
            if s.lower().endswith('.d'):
                s = s[:-2]
            match = re.match(r'^(.*?_R\d+)', s)
            if match is not None:
                s = match.group(1)
            return s

        plot_df['RunLabel'] = plot_df[run_col].astype(str).map(_norm_run)

        # If annotation exists, map run labels to annotation Runs values
        if file_map.get('annotation') is not None:
            try:
                annotation_content, annotation_filename = file_map['annotation']
                ann_df = _read_uploaded_csv(annotation_content, annotation_filename)
                if not ann_df.empty and 'Runs' in ann_df.columns:
                    sample_col = None
                    run_keys = pd.Series(plot_df['RunLabel'].unique())
                    for col in ann_df.columns:
                        if col == 'Runs':
                            continue
                        if ann_df[col].astype(str).map(_norm_run).isin(run_keys).any():
                            sample_col = col
                            break

                    if sample_col is None:
                        sample_col = ann_df.columns[0]

                    ann_map = dict(zip(ann_df[sample_col].astype(str).map(_norm_run), ann_df['Runs'].astype(str)))
                    plot_df['RunLabel'] = plot_df['RunLabel'].map(ann_map).fillna(plot_df['RunLabel'])
            except Exception:
                pass

        # Keep DIA-like display. If values are already log-intensities, do not log-transform again.
        if intensity_col.lower().startswith('log'):
            plot_df['DisplayValue'] = plot_df[intensity_col]
            y_axis_title = intensity_col
            hover_label = intensity_col
        else:
            positive_mask = plot_df[intensity_col] >= 0
            plot_df = plot_df[positive_mask]
            if plot_df.empty:
                return empty_fig, 'No valid non-negative intensity values found for log2 transformation', hidden_style, protein_options
            plot_df['DisplayValue'] = np.log2(plot_df[intensity_col] + 1)
            y_axis_title = 'Log2(Intensity)'
            hover_label = 'Log2(Intensity)'

        fig = go.Figure()
        unique_precursors = sorted(plot_df['Precursor.Info'].dropna().astype(str).unique())
        colors = px.colors.qualitative.Plotly
        if len(unique_precursors) > len(colors):
            colors = colors * (len(unique_precursors) // len(colors) + 1)
        color_map = {prec: colors[i % len(colors)] for i, prec in enumerate(unique_precursors)}

        run_order = plot_df['RunLabel'].drop_duplicates()
        run_order_dict = {run: i for i, run in enumerate(run_order)}
        show_protein_intensity = 'show' in (show_intensities or [])

        for precursor in unique_precursors:
            prec_df = plot_df[plot_df['Precursor.Info'] == precursor].copy()
            prec_df['run_index'] = prec_df['RunLabel'].map(run_order_dict)
            prec_df = (
                prec_df
                .groupby('RunLabel', as_index=False)
                .agg({
                    'DisplayValue': 'mean',
                    intensity_col: 'mean'
                })
            )
            prec_df['run_index'] = prec_df['RunLabel'].map(run_order_dict)
            prec_df = prec_df.sort_values('run_index').drop('run_index', axis=1)

            if show_protein_intensity:
                trace_color = 'rgba(128, 128, 128, 0.3)'
                trace_opacity = 0.3
            else:
                trace_color = color_map[precursor]
                trace_opacity = 0.8

            fig.add_trace(go.Scatter(
                x=prec_df['RunLabel'],
                y=prec_df['DisplayValue'],
                mode='lines+markers',
                name=precursor,
                line=dict(color=trace_color, width=2),
                marker=dict(size=8, opacity=trace_opacity),
                customdata=prec_df[[intensity_col]].to_numpy(),
                hovertemplate=f'<b>%{{fullData.name}}</b><br>Run: %{{x}}<br>Original intensity: %{{customdata[0]:,.3f}}<br>{hover_label}: %{{y:.3f}}<extra></extra>',
                visible=True
            ))

        if show_protein_intensity:
            if protein_intensity_col is not None:
                protein_df = plot_df[['RunLabel', protein_intensity_col]].dropna(subset=[protein_intensity_col]).copy()
                if not protein_df.empty:
                    if protein_intensity_col.lower().startswith('log'):
                        protein_df['ProteinDisplayValue'] = protein_df[protein_intensity_col]
                        protein_hover_label = protein_intensity_col
                    else:
                        protein_df = protein_df[protein_df[protein_intensity_col] >= 0]
                        protein_df['ProteinDisplayValue'] = np.log2(protein_df[protein_intensity_col] + 1)
                        protein_hover_label = 'Log2(Protein Intensity)'

                    protein_df = protein_df.groupby('RunLabel', as_index=False).agg(
                        **{
                            'ProteinDisplayValue': ('ProteinDisplayValue', 'mean'),
                            'ProteinOriginal': (protein_intensity_col, 'mean')
                        }
                    )
                else:
                    protein_df = pd.DataFrame()
                    protein_hover_label = 'Log2(Protein Intensity)'
            else:
                # Fallback when no explicit protein-level column exists in msstats.csv.
                protein_df = plot_df.groupby('RunLabel', as_index=False).agg(
                    **{
                        'ProteinDisplayValue': ('DisplayValue', 'mean'),
                        'ProteinOriginal': (intensity_col, 'mean')
                    }
                )
                protein_hover_label = 'Mean Log2(Peptide Intensity)'

            if not protein_df.empty:
                protein_df['run_index'] = protein_df['RunLabel'].map(run_order_dict)
                protein_df = protein_df.sort_values('run_index').drop('run_index', axis=1)

                fig.add_trace(go.Scatter(
                    x=protein_df['RunLabel'],
                    y=protein_df['ProteinDisplayValue'],
                    mode='lines+markers',
                    name='Protein Intensity (Overall)',
                    line=dict(color='#dc2626', width=3),
                    marker=dict(size=10, opacity=1.0, symbol='star'),
                    customdata=protein_df[['ProteinOriginal']].to_numpy(),
                    hovertemplate=f'<b>Protein Intensity (Overall)</b><br>Run: %{{x}}<br>Original intensity: %{{customdata[0]:,.3f}}<br>{protein_hover_label}: %{{y:.3f}}<extra></extra>',
                    visible=True
                ))

        fig.update_xaxes(
            type='category',
            categoryorder='array',
            categoryarray=list(run_order)
        )

        fig.update_layout(
            template='plotly_white',
            xaxis_title='Run',
            yaxis_title=y_axis_title,
            margin=dict(l=40, r=20, t=120, b=100),
            xaxis_tickangle=-30,
            hovermode='closest',
            showlegend=True,
            legend=dict(
                orientation='h',
                yanchor='top',
                y=-1,
                xanchor='center',
                x=0.5,
                bgcolor='rgba(255, 255, 255, 0.8)',
                bordercolor='rgba(0, 0, 0, 0.2)',
                borderwidth=1
            )
        )

        return fig, '', shown_style, protein_options
    except Exception as e:
        return empty_fig, f"Error parsing msstats.csv: {str(e)}", hidden_style, default_options


@callback(
    [
        Output('dda-precursors-bar-plot', 'figure'),
        Output('dda-proteins-bar-plot', 'figure'),
        Output('dda-report-stats-message', 'children'),
        Output('dda-report-stats-plots-row', 'style')
    ],
    Input('upload-data-dda-explore', 'contents'),
    State('upload-data-dda-explore', 'filename')
)
def update_dda_report_stats_plots(contents, filenames):
    empty_prec = go.Figure()
    empty_prot = go.Figure()

    if contents is None or filenames is None:
        return empty_prec, empty_prot, 'Please upload msstats.csv or PRIME_format_output.csv for visualization', {'display': 'none'}

    file_map = _get_dda_uploaded_files(contents, filenames)
    if file_map is None:
        return empty_prec, empty_prot, 'Please upload msstats.csv or PRIME_format_output.csv for visualization', {'display': 'none'}

    try:
        candidate_dfs = []
        if file_map.get('prime') is not None:
            prime_content, prime_filename = file_map['prime']
            candidate_dfs.append(_read_uploaded_csv(prime_content, prime_filename))
        if file_map.get('msstats') is not None:
            msstats_content, msstats_filename = file_map['msstats']
            candidate_dfs.append(_read_uploaded_csv(msstats_content, msstats_filename))

        if not candidate_dfs:
            return empty_prec, empty_prot, 'Please upload msstats.csv or PRIME_format_output.csv for visualization', {'display': 'none'}

        full_data = None
        run_col = None
        genes_col = None
        intensity_col = None

        for df in candidate_dfs:
            if df is None or df.empty:
                continue
            rc = next((c for c in ['Runs', 'Run', 'File.Name', 'FileName', 'Run.Name', 'Name'] if c in df.columns), None)
            gc = next((c for c in ['Genes', 'Gene.Names', 'ProteinName', 'Protein', 'Protein.Group', 'Protein.Ids'] if c in df.columns), None)
            ic = next((c for c in ['Intensity', 'Abundance', 'Area', 'area', 'LogIntensities'] if c in df.columns), None)
            if rc is not None and gc is not None and ic is not None:
                full_data = df.copy()
                run_col = rc
                genes_col = gc
                intensity_col = ic
                break

        if full_data is None:
            return (
                empty_prec,
                empty_prot,
                'Could not find required columns (Runs, Genes, Intensity) in uploaded DDA files',
                {'display': 'none'}
            )

        full_data = full_data[[run_col, genes_col, intensity_col]].rename(
            columns={run_col: 'Runs', genes_col: 'Genes', intensity_col: 'Intensity'}
        )

        def _norm_run(v):
            s = str(v).strip().split('\\')[-1]
            if s.lower().endswith('.d'):
                s = s[:-2]
            match = re.match(r'^(.*?_R\d+)', s)
            if match is not None:
                s = match.group(1)
            return s

        full_data['Runs'] = full_data['Runs'].astype(str).map(_norm_run).str.strip()
        full_data['Genes'] = full_data['Genes'].astype(str).str.strip()
        full_data['Intensity'] = pd.to_numeric(full_data['Intensity'], errors='coerce')

        # Apply the exact counting approach requested by the user.
        precursor_counts = (
            full_data
            .dropna(subset=['Intensity'])
            .groupby(['Runs'])
            .size()
            .reset_index(name='count')
        )

        protein_counts = (
            full_data
            .dropna(subset=['Intensity'])
            .groupby(['Genes', 'Runs'])
            .size()
            .reset_index(name='count')
            .groupby(['Runs'])
            .size()
            .reset_index(name='count')
        )

        if precursor_counts.empty and protein_counts.empty:
            return empty_prec, empty_prot, 'No rows with valid Intensity values were found', {'display': 'none'}

        # Optional mapping/order from annotation Runs labels.
        annotation_order = None
        if file_map.get('annotation') is not None:
            try:
                annotation_content, annotation_filename = file_map['annotation']
                ann_df = _read_uploaded_csv(annotation_content, annotation_filename)
                if not ann_df.empty and 'Runs' in ann_df.columns:
                    annotation_order = ann_df['Runs'].astype(str).map(_norm_run).str.strip().tolist()
            except Exception:
                pass

        if annotation_order:
            clean_order = [v for v in annotation_order if v != '']
            clean_order = list(dict.fromkeys(clean_order))

            def _apply_order(df):
                unmatched = [v for v in df['Runs'].tolist() if v not in clean_order]
                category_order = clean_order + list(dict.fromkeys(unmatched))
                out = df.copy()
                out['Runs'] = pd.Categorical(out['Runs'], categories=category_order, ordered=True)
                return out.sort_values('Runs')

            precursor_counts = _apply_order(precursor_counts)
            protein_counts = _apply_order(protein_counts)

        prec_fig = px.bar(
            precursor_counts,
            x='Runs',
            y='count',
            title='Precursors Identified by Runs',
            text='count',
            color_discrete_sequence=['#2563eb']
        )
        prot_fig = px.bar(
            protein_counts,
            x='Runs',
            y='count',
            title='Proteins Identified by Runs',
            text='count',
            color_discrete_sequence=['#f97316']
        )

        for fig in [prec_fig, prot_fig]:
            fig.update_traces(
                texttemplate='%{text:.0f}',
                textposition='outside',
                hovertemplate='%{x}<br>%{y:.0f}<extra></extra>'
            )
            fig.update_layout(
                template='plotly_white',
                xaxis_title='Runs',
                yaxis_title='Count',
                margin=dict(l=40, r=10, t=60, b=80),
                xaxis_tickangle=-30,
                autosize=True
            )

        return prec_fig, prot_fig, '', {'display': 'flex'}
    except Exception as e:
        return empty_prec, empty_prot, f"Error parsing DDA report stats: {str(e)}", {'display': 'none'}


@callback(
    [
        Output('dda-bait-coverage-plot', 'figure'),
        Output('dda-bait-coverage-message', 'children'),
        Output('dda-bait-coverage-plots-row', 'style')
    ],
    Input('upload-data-dda-explore', 'contents'),
    State('upload-data-dda-explore', 'filename')
)
def update_dda_bait_coverage_summary(contents, filenames):
    hidden_style = {'display': 'none'}
    shown_style = {'display': 'flex'}
    empty_fig = go.Figure()
    empty_fig.update_layout(template='plotly_white', margin=dict(l=30, r=20, t=40, b=30))

    if contents is None or filenames is None:
        return empty_fig, 'Please upload PRIME_format_output.csv for coverage summary', hidden_style

    file_map = _get_dda_uploaded_files(contents, filenames)
    if file_map is None or file_map.get('prime') is None:
        return empty_fig, 'Please upload PRIME_format_output.csv for coverage summary', hidden_style

    try:
        prime_content, prime_filename = file_map['prime']
        prime_decoded = _decode_upload_content(prime_content)
        if prime_decoded is None:
            return empty_fig, 'PRIME_format_output.csv content is empty or invalid', hidden_style

        # PRIME_format_output.csv is expected to be matrix-like (same as report.unique_genes_matrix.tsv).
        prime_text = prime_decoded.decode('utf-8', errors='replace')
        df_matrix = pd.read_csv(io.StringIO(prime_text), sep=None, engine='python', index_col=0)
        if df_matrix.empty:
            return empty_fig, 'PRIME_format_output.csv is empty', hidden_style

        # Preserve missingness for coverage calculations.
        df_numeric = df_matrix.apply(pd.to_numeric, errors='coerce')

        def _norm_run(v):
            s = str(v).strip().split('\\')[-1]
            if s.lower().endswith('.d'):
                s = s[:-2]
            match = re.match(r'^(.*?_R\d+)', s)
            if match is not None:
                s = match.group(1)
            return s

        # Normalize matrix column labels.
        normalized_cols = pd.Index(df_numeric.columns.astype(str).map(_norm_run).str.replace('\\', '', regex=False).str.strip())
        run_labels = normalized_cols.copy()

        # Prefer annotation Runs labels when available.
        if file_map.get('annotation') is not None:
            try:
                annotation_content, annotation_filename = file_map['annotation']
                ann_df = _read_uploaded_csv(annotation_content, annotation_filename)
                if not ann_df.empty and 'Runs' in ann_df.columns:
                    sample_col = None
                    run_keys = pd.Series(normalized_cols)
                    for col in ann_df.columns:
                        if col == 'Runs':
                            continue
                        if ann_df[col].astype(str).map(_norm_run).isin(run_keys).any():
                            sample_col = col
                            break
                    if sample_col is None:
                        sample_col = ann_df.columns[0]

                    ann_map = dict(zip(ann_df[sample_col].astype(str).map(_norm_run), ann_df['Runs'].astype(str).map(_norm_run)))
                    run_labels = pd.Index([ann_map.get(c, c) for c in normalized_cols])
            except Exception:
                pass

        col_to_bait = run_labels.str.split('_R').str[0]

        replicate_nums = pd.to_numeric(run_labels.str.extract(r'_R(\d+)\s*$')[0], errors='coerce')
        if replicate_nums.notna().any():
            max_reps = int(replicate_nums.max())
        else:
            max_reps = int(col_to_bait.value_counts().max()) if len(col_to_bait) > 0 else 1
        max_reps = max(1, max_reps)

        summary_rows = []
        for bait in sorted(pd.unique(col_to_bait)):
            bait_cols = df_numeric.columns[col_to_bait == bait]
            if len(bait_cols) == 0:
                continue

            # In matrix data: each row is a protein, each bait column is one run.
            measured_counts = df_numeric[bait_cols].gt(0).sum(axis=1)
            measured_counts_capped = measured_counts.clip(upper=max_reps)

            row = {
                'BaitProtein': bait,
                'TotalProteins': int(df_numeric.shape[0]),
                'NoMeasurements': int((measured_counts_capped == 0).sum())
            }
            for k in range(max_reps, 0, -1):
                row[f'Meas{k}'] = int((measured_counts_capped == k).sum())
            summary_rows.append(row)

        if not summary_rows:
            return empty_fig, 'No bait groups were found in PRIME_format_output.csv', hidden_style

        summary_df = pd.DataFrame(summary_rows)
        metric_map = {f'Meas{k}': f'{k} measurements' for k in range(max_reps, 0, -1)}
        metric_map['NoMeasurements'] = '0 measurements'

        abs_df = summary_df.melt(
            id_vars=['BaitProtein'],
            value_vars=list(metric_map.keys()),
            var_name='Metric',
            value_name='ProteinCount'
        )
        abs_df['Metric'] = abs_df['Metric'].map(metric_map)

        pct_df = abs_df.merge(summary_df[['BaitProtein', 'TotalProteins']], on='BaitProtein', how='left')
        pct_df['Percent'] = np.where(
            pct_df['TotalProteins'] > 0,
            (pct_df['ProteinCount'] / pct_df['TotalProteins']) * 100,
            0
        )

        combined_fig = px.bar(
            pct_df,
            x='BaitProtein',
            y='ProteinCount',
            color='Metric',
            barmode='group',
            custom_data=['Percent'],
            title=''
        )
        combined_fig.update_traces(
            hovertemplate='Bait: %{x}<br>Category: %{fullData.name}<br>Count: %{y:.0f}<br>Percent: %{customdata[0]:.1f}%<extra></extra>'
        )
        combined_fig.update_layout(
            template='plotly_white',
            xaxis_title='Bait Protein',
            yaxis_title='Protein Count',
            legend_title='Coverage Category',
            margin=dict(l=40, r=20, t=60, b=90),
            xaxis_tickangle=-20
        )

        return combined_fig, '', shown_style
    except Exception as e:
        return empty_fig, f"Error computing DDA coverage summary: {str(e)}", hidden_style


@callback(
    Output('experimental-design-summary', 'children'),
    Input('upload-data', 'contents'),
    State('upload-data', 'filename')
)
def update_experimental_design_summary(contents, filenames):
    if contents is None or filenames is None:
        return html.Div("Please upload Annotation.csv to view experimental design summary", style={'color': '#666'})

    if isinstance(contents, str):
        contents = [contents]
        filenames = [filenames]

    annotation_content = None
    annotation_filename = None
    for c, n in zip(contents, filenames):
        name = str(n).lower()
        if 'annotation' in name:
            annotation_content = c
            annotation_filename = str(n)
            break

    if annotation_content is None or annotation_filename is None:
        return html.Div("Please upload Annotation.csv to view experimental design summary", style={'color': '#666'})

    try:
        _, ann_content_string = annotation_content.split(',')
        ann_decoded = base64.b64decode(ann_content_string)

        if annotation_filename.lower().endswith('.csv'):
            ann_df = pd.read_csv(io.StringIO(ann_decoded.decode('utf-8')))
        elif annotation_filename.lower().endswith('.tsv') or annotation_filename.lower().endswith('.txt'):
            ann_df = pd.read_csv(io.StringIO(ann_decoded.decode('utf-8')), sep='\t')
        elif annotation_filename.lower().endswith('.xlsx') or annotation_filename.lower().endswith('.xls'):
            ann_df = pd.read_excel(io.BytesIO(ann_decoded))
        else:
            return html.Div("Unsupported annotation file format", style={'color': '#b02a37'})

        if ann_df.empty:
            return html.Div("Annotation file is empty", style={'color': '#b02a37'})

        run_col = 'Runs' if 'Runs' in ann_df.columns else ann_df.columns[0]
        run_series = ann_df[run_col].astype(str).str.strip()
        run_series = run_series[run_series != '']

        if run_series.empty:
            return html.Div("No run labels found in Annotation file", style={'color': '#b02a37'})

        # Conditions: unique strings after '-' with trailing replicate suffix removed.
        condition_series = run_series.str.split('_', n=1).str[0].str.split('-', n=1).str[-1]
        condition_series = condition_series.str.replace(r'_R\d+.*$', '', regex=True).str.strip()
        condition_count = int(condition_series[condition_series != ''].nunique())

        # Biological replicates: largest number after '_R'.
        bio_rep = pd.to_numeric(run_series.str.extract(r'_R(\d+)')[0], errors='coerce')
        biological_replicates = int(bio_rep.max()) if bio_rep.notna().any() else 0

        # Technical replicates: unique run IDs before '_R'.
        technical_prefix = run_series.str.split('_R').str[0].str.strip()
        technical_replicates = int(technical_prefix[technical_prefix != ''].nunique())

        # Number of MS runs: number of rows in annotation.
        ms_runs = int(ann_df.shape[0])

        return html.Div([
            html.P(f"Number of conditions: {condition_count}", style={'marginBottom': '6px'}),
            html.P(f"Biological replicates: {biological_replicates}", style={'marginBottom': '6px'}),
            html.P(f"Technical replicates: {technical_replicates}", style={'marginBottom': '6px'}),
            html.P(f"Number of MS runs: {ms_runs}", style={'marginBottom': '0'})
        ])
    except Exception as e:
        return html.Div(f"Error parsing Annotation file: {str(e)}", style={'color': '#b02a37'})


@callback(
    Output('dataset-summary', 'children'),
    Input('upload-data', 'contents'),
    State('upload-data', 'filename')
)
def update_dataset_summary(contents, filenames):
    if contents is None or filenames is None:
        return html.Div("Please upload report.parquet to view dataset summary", style={'color': '#666'})

    if isinstance(contents, str):
        contents = [contents]
        filenames = [filenames]

    report_content = None
    report_filename = None
    for c, n in zip(contents, filenames):
        name = str(n).lower()
        if name.endswith('report.parquet') or name == 'report.parquet':
            report_content = c
            report_filename = str(n)
            break

    if report_content is None:
        return html.Div("Please upload report.parquet to view dataset summary", style={'color': '#666'})

    try:
        report_decoded = _decode_upload_content(report_content)
        if report_decoded is None:
            return html.Div("Uploaded report.parquet content is empty or invalid", style={'color': '#b02a37'})

        report_df = pd.read_parquet(io.BytesIO(report_decoded))
        if report_df.empty:
            return html.Div("report.parquet is empty", style={'color': '#b02a37'})

        protein_col = next((c for c in ['Protein IDs', 'Protein.Ids', 'Protein.Group', 'Protein.Groups'] if c in report_df.columns), None)
        precursor_col = next((c for c in ['Precursor Id', 'Precursor.Id', 'Precursor', 'PrecursorId'] if c in report_df.columns), None)
        intensity_col = next((c for c in ['Intensity', 'Precursor.Normalised', 'Precursor.Quantity', 'MS2.Quantity'] if c in report_df.columns), None)

        missing_cols = []
        if protein_col is None:
            missing_cols.append('Protein IDs')
        if precursor_col is None:
            missing_cols.append('Precursor Id')
        if intensity_col is None:
            missing_cols.append('Intensity')

        if missing_cols:
            return html.Div(
                f"Missing required columns in report.parquet: {', '.join(missing_cols)}",
                style={'color': '#b02a37'}
            )

        unique_proteins = int(report_df[protein_col].astype(str).str.strip().replace('', np.nan).dropna().nunique())
        unique_precursors = int(report_df[precursor_col].astype(str).str.strip().replace('', np.nan).dropna().nunique())
        feature_count = int(report_df.shape[0])

        intensity_series = pd.to_numeric(report_df[intensity_col], errors='coerce').dropna()
        if intensity_series.empty:
            intensity_text = 'No valid numeric intensity values'
        else:
            min_intensity = float(intensity_series.min())
            max_intensity = float(intensity_series.max())
            intensity_text = f"{min_intensity:,.3f} to {max_intensity:,.3f}"

        return html.Div([
            html.P(f"Number of proteins: {unique_proteins}", style={'marginBottom': '6px'}),
            html.P(f"Number of precursor: {unique_precursors}", style={'marginBottom': '6px'}),
            html.P(f"Number of features: {feature_count}", style={'marginBottom': '6px'}),
            html.P(f"Intensity range: {intensity_text}", style={'marginBottom': '0'})
        ])
    except Exception as e:
        return html.Div(f"Error parsing report.parquet: {str(e)}", style={'color': '#b02a37'})


@callback(
    [
        Output('specific-protein-scatter', 'figure'),
        Output('specific-protein-message', 'children'),
        Output('specific-protein-scatter', 'style'),
        Output('specific-protein-selector', 'options')
    ],
    Input('upload-data', 'contents'),
    Input('specific-protein-selector', 'value'),
    Input('show-protein-intensities', 'value'),
    State('upload-data', 'filename')
)
def update_specific_protein_scatter(contents, selected_protein, show_intensities, filenames):
    empty_fig = go.Figure()
    empty_fig.update_layout(template='plotly_white', margin=dict(l=30, r=20, t=40, b=30))
    hidden_style = {'height': '500px', 'width': '100%', 'display': 'none'}
    shown_style = {'height': '500px', 'width': '100%', 'display': 'block'}
    default_options = []

    if contents is None or filenames is None:
        return empty_fig, "Please upload report.parquet for specific protein profiling", hidden_style, default_options

    if isinstance(contents, str):
        contents = [contents]
        filenames = [filenames]

    report_content = None
    report_filename = None
    annotation_content = None
    annotation_filename = None

    for c, n in zip(contents, filenames):
        lower_name = str(n).lower()
        if lower_name == 'report.parquet' or lower_name.endswith('report.parquet'):
            report_content = c
            report_filename = str(n)
        elif 'annotation' in lower_name:
            annotation_content = c
            annotation_filename = str(n)

    if report_content is None or report_filename is None:
        return empty_fig, "Please upload report.parquet for specific protein profiling", hidden_style, default_options

    try:
        decoded = _decode_upload_content(report_content)
        if decoded is None:
            return empty_fig, "Uploaded report.parquet content is empty or invalid", hidden_style, default_options

        report_df = pd.read_parquet(io.BytesIO(decoded))
        if report_df.empty:
            return empty_fig, "report.parquet is empty", hidden_style, default_options

        y_col = None
        for col in ['Precursor.Normalized', 'Precursor.Normalised']:
            if col in report_df.columns:
                y_col = col
                break

        run_col = None
        for col in ['Run', 'Runs', 'File.Name', 'FileName', 'Run.Name', 'Name']:
            if col in report_df.columns:
                run_col = col
                break

        protein_col = None
        for col in ['Genes', 'Gene.Names', 'Protein IDs', 'Protein.Ids', 'Protein.Group', 'Protein.Groups']:
            if col in report_df.columns:
                protein_col = col
                break

        missing_cols = []
        if y_col is None:
            missing_cols.append('Precursor.Normalized')
        if run_col is None:
            missing_cols.append('Run')

        if missing_cols:
            return (
                empty_fig,
                f"Missing required columns in report.parquet: {', '.join(missing_cols)}",
                hidden_style,
                default_options
            )

        cols_to_include = [run_col, y_col]
        if protein_col is not None:
            cols_to_include.append(protein_col)
        precursor_id_col = next((c for c in ['Precursor.Id', 'Precursor Id', 'PrecursorId'] if c in report_df.columns), None)
        precursor_charge_col = next((c for c in ['Precursor.Charge', 'Precursor Charge', 'Charge'] if c in report_df.columns), None)
        if precursor_id_col is not None:
            cols_to_include.append(precursor_id_col)
        if precursor_charge_col is not None:
            cols_to_include.append(precursor_charge_col)
        
        # Detect PG.MaxLFQ column for protein intensity
        pg_maxlfq_col = next((c for c in ['PG.MaxLFQ', 'PG.Quantity', 'Protein.Quantity'] if c in report_df.columns), None)
        if pg_maxlfq_col is not None:
            cols_to_include.append(pg_maxlfq_col)

        plot_df = report_df[cols_to_include].copy()
        plot_df[y_col] = pd.to_numeric(plot_df[y_col], errors='coerce')
        plot_df = plot_df.dropna(subset=[y_col])

        if precursor_id_col is not None and precursor_charge_col is not None:
            plot_df['Precursor.Info'] = plot_df[precursor_id_col].astype(str) + ' (Z=' + plot_df[precursor_charge_col].astype(str) + ')'
        elif precursor_id_col is not None:
            plot_df['Precursor.Info'] = plot_df[precursor_id_col].astype(str)

        if plot_df.empty:
            return empty_fig, "No valid numeric values found in Precursor.Normalized", hidden_style, default_options

        def _norm_run(v):
            s = str(v).strip().split('\\')[-1]
            if s.lower().endswith('.d'):
                s = s[:-2]
            return s

        plot_df['RunLabel'] = plot_df[run_col].astype(str).map(_norm_run)

        if annotation_content is not None and annotation_filename is not None:
            try:
                ann_decoded = _decode_upload_content(annotation_content)
                if ann_decoded is not None:
                    if annotation_filename.lower().endswith('.csv'):
                        ann_df = pd.read_csv(io.StringIO(ann_decoded.decode('utf-8')))
                    elif annotation_filename.lower().endswith('.tsv') or annotation_filename.lower().endswith('.txt'):
                        ann_df = pd.read_csv(io.StringIO(ann_decoded.decode('utf-8')), sep='\t')
                    elif annotation_filename.lower().endswith('.xlsx') or annotation_filename.lower().endswith('.xls'):
                        ann_df = pd.read_excel(io.BytesIO(ann_decoded))
                    else:
                        ann_df = None

                    if ann_df is not None and 'Runs' in ann_df.columns:
                        ann_key_col = 'File Name' if 'File Name' in ann_df.columns else ann_df.columns[0]
                        ann_key = ann_df[ann_key_col].astype(str).map(_norm_run)
                        ann_map = dict(zip(ann_key, ann_df['Runs'].astype(str)))
                        plot_df['RunLabel'] = plot_df['RunLabel'].map(ann_map).fillna(plot_df['RunLabel'])
            except Exception:
                pass

        if protein_col is not None:
            plot_df['ProteinLabel'] = plot_df[protein_col].astype(str).str.strip()
            protein_values = sorted([p for p in plot_df['ProteinLabel'].unique() if p not in ['', 'nan', 'None']])
            protein_options = [{'label': p, 'value': p} for p in protein_values]
        else:
            plot_df['ProteinLabel'] = 'Unknown'
            protein_options = default_options

        if protein_col is not None:
            if not protein_options:
                return empty_fig, "No valid protein labels found in report.parquet", hidden_style, default_options

            option_values = [o['value'] for o in protein_options]
            current_protein = selected_protein if selected_protein in option_values else option_values[0]
            plot_df = plot_df[plot_df['ProteinLabel'] == current_protein]
            if plot_df.empty:
                return empty_fig, f"No values found for selected protein: {current_protein}", hidden_style, protein_options

        # Apply log2 transformation
        plot_df['DisplayValue'] = np.log2(plot_df[y_col] + 1)
        
        # Check if we should show protein intensities and if PG.MaxLFQ column exists
        show_pg_maxlfq = 'show' in show_intensities and pg_maxlfq_col is not None
        if show_pg_maxlfq:
            plot_df['PG_DisplayValue'] = np.log2(pd.to_numeric(plot_df[pg_maxlfq_col], errors='coerce') + 1)
        
        # Create figure with lines and markers colored by precursor
        fig = go.Figure()
        
        # Get unique precursors and create color map
        if 'Precursor.Info' in plot_df.columns:
            unique_precursors = sorted(plot_df['Precursor.Info'].unique())
            colors = px.colors.qualitative.Plotly
            if len(unique_precursors) > len(colors):
                colors = colors * (len(unique_precursors) // len(colors) + 1)
            color_map = {prec: colors[i % len(colors)] for i, prec in enumerate(unique_precursors)}
            
            # Get the run order from the original data (as it appears)
            run_order = plot_df['RunLabel'].drop_duplicates()
            run_order_dict = {run: i for i, run in enumerate(run_order)}
            
            # Add traces for each precursor
            for precursor in unique_precursors:
                prec_df = plot_df[plot_df['Precursor.Info'] == precursor].copy()
                # Sort by the original run order to maintain sequence and avoid redundant lines
                prec_df['run_index'] = prec_df['RunLabel'].map(run_order_dict)
                prec_df = (
                    prec_df
                    .groupby('RunLabel', as_index=False)
                    .agg({'DisplayValue': 'mean'})
                )
                prec_df['run_index'] = prec_df['RunLabel'].map(run_order_dict)
                prec_df = prec_df.sort_values('run_index').drop('run_index', axis=1)
                
                # If showing protein intensities, make precursor traces grey and transparent
                if show_pg_maxlfq:
                    trace_color = 'rgba(128, 128, 128, 0.3)'
                    trace_opacity = 0.3
                else:
                    trace_color = color_map[precursor]
                    trace_opacity = 0.8
                
                fig.add_trace(go.Scatter(
                    x=prec_df['RunLabel'],
                    y=prec_df['DisplayValue'],
                    mode='lines+markers+text',
                    name=precursor,
                    line=dict(color=trace_color, width=2),
                    marker=dict(size=8, opacity=trace_opacity),
                    hovertemplate='<b>%{fullData.name}</b><br>Run: %{x}<br>Log2(Intensity): %{y:.3f}<extra></extra>',
                    visible=True
                ))
            
            # Add PG.MaxLFQ trace if checkbox is checked
            if show_pg_maxlfq:
                pg_df = plot_df[['RunLabel', 'PG_DisplayValue']].dropna(subset=['PG_DisplayValue']).copy()
                pg_df = pg_df.groupby('RunLabel', as_index=False).agg({'PG_DisplayValue': 'mean'})
                pg_df['run_index'] = pg_df['RunLabel'].map(run_order_dict)
                pg_df = pg_df.sort_values('run_index').drop('run_index', axis=1)
                
                fig.add_trace(go.Scatter(
                    x=pg_df['RunLabel'],
                    y=pg_df['PG_DisplayValue'],
                    mode='lines+markers',
                    name='Protein Intensity (PG.MaxLFQ)',
                    line=dict(color='#dc2626', width=3),
                    marker=dict(size=10, opacity=1.0, symbol='star'),
                    hovertemplate='<b>Protein Intensity (PG.MaxLFQ)</b><br>Run: %{x}<br>Log2(Intensity): %{y:.3f}<extra></extra>',
                    visible=True
                ))
            fig.update_xaxes(
                type='category',
                categoryorder='array',
                categoryarray=list(run_order)
            )
        else:
            # Fallback if Precursor.Info not available
            fig = px.strip(
                plot_df,
                x='RunLabel',
                y='DisplayValue',
                hover_data={'ProteinLabel': True, 'RunLabel': True, 'DisplayValue': ':.3f'},
                title=''
            )
            fig.update_traces(marker=dict(size=6, opacity=0.65, color='#2563eb'))
        
        fig.update_layout(
            template='plotly_white',
            xaxis_title='Run',
            yaxis_title='Log2(Precursor.Normalized)',
            margin=dict(l=40, r=20, t=120, b=100),
            xaxis_tickangle=-30,
            hovermode='closest',
            showlegend=True,
            legend=dict(
                orientation='h',
                yanchor='top',
                y=-1,
                xanchor='center',
                x=0.5,
                bgcolor='rgba(255, 255, 255, 0.8)',
                bordercolor='rgba(0, 0, 0, 0.2)',
                borderwidth=1
            )
        )

        return fig, "", shown_style, protein_options
    except Exception as e:
        return empty_fig, f"Error parsing report.parquet: {str(e)}", hidden_style, default_options

@callback(
    [
        Output('precursors_bar_plot', 'figure'),
        Output('proteins_bar_plot', 'figure'),
        Output('report-stats-message', 'children'),
        Output('report-stats-plots-row', 'style')
    ],
        Input('upload-data', 'contents'),
        State('upload-data', 'filename')
        )

def update_report_stats_plots(contents, filenames):
    empty_prec = go.Figure()
    empty_prot = go.Figure()

    if contents is None or filenames is None:
        return empty_prec, empty_prot, "Please upload report.tsv or report.parquet for visualization", {'display': 'none'}

    if isinstance(contents, str):
        contents = [contents]
        filenames = [filenames]

    report_content = None
    report_filename = None
    annotation_content = None
    annotation_filename = None

    for c, n in zip(contents, filenames):
        name = str(n).lower()
        if (
            name == 'report.tsv'
            or name.endswith('report.parquet')
            or name == 'report.stats.tsv'
            or 'report.stats.tsv' in name
        ):
            report_content = c
            report_filename = str(n)
        elif 'annotation' in name:
            annotation_content = c
            annotation_filename = str(n)

    if report_content is None:
        return (
            empty_prec,
            empty_prot,
            "Please upload report.tsv or report.parquet for visualization",
            {'display': 'none'}
        )

    try:
        report_decoded = _decode_upload_content(report_content)
        if report_decoded is None:
            msg = (
                "Uploaded report content is empty or incomplete. "
                "This often happens when the file is too large for browser upload. "
                "Please use report.parquet (recommended) or a smaller filtered report file."
            )
            return empty_prec, empty_prot, msg, {'display': 'none'}
        if report_filename is not None and report_filename.lower().endswith('.parquet'):
            report_df = pd.read_parquet(io.BytesIO(report_decoded))
        else:
            report_df = pd.read_csv(io.StringIO(report_decoded.decode('utf-8')), sep='\t')

        required_cols = ['Protein.Q.Value', 'Proteotypic']
        missing = [c for c in required_cols if c not in report_df.columns]
        if missing:
            msg = f"Missing columns in report file: {', '.join(missing)}"
            return empty_prec, empty_prot, msg, {'display': 'none'}

        # Filter detailed report rows before computing run-level counts.
        qvals = pd.to_numeric(report_df['Protein.Q.Value'], errors='coerce')

        proteotypic_raw = report_df['Proteotypic']
        if pd.api.types.is_numeric_dtype(proteotypic_raw):
            proteotypic_mask = pd.to_numeric(proteotypic_raw, errors='coerce').fillna(0).eq(1)
        else:
            proteotypic_norm = proteotypic_raw.astype(str).str.strip().str.lower()
            proteotypic_mask = proteotypic_norm.isin({'1', 'true', 't', 'yes'})

        filtered_df = report_df[(qvals <= 0.01) & proteotypic_mask].copy()
        if filtered_df.empty:
            msg = "No rows pass filtering (Protein.Q.Value <= 0.01 and Proteotypic == 1)"
            return empty_prec, empty_prot, msg, {'display': 'none'}

        # Determine a row label column in report file.
        report_label_col = None
        for col in ['Run', 'Runs', 'File.Name', 'FileName', 'Run.Name', 'Name']:
            if col in filtered_df.columns:
                report_label_col = col
                break
        if report_label_col is None:
            msg = "Missing run label column in report file"
            return empty_prec, empty_prot, msg, {'display': 'none'}

        precursor_col = None
        for col in ['Precursor.Id', 'Precursor', 'PrecursorId', 'Modified.Sequence', 'Stripped.Sequence']:
            if col in filtered_df.columns:
                precursor_col = col
                break

        protein_col = None
        for col in ['Protein.Group', 'Protein.Ids', 'Protein.Groups', 'Protein.Names', 'Genes', 'Gene.Names']:
            if col in filtered_df.columns:
                protein_col = col
                break

        if precursor_col is not None and protein_col is not None:
            grouped = filtered_df.groupby(report_label_col, dropna=False)
            plot_df = grouped.agg(
                **{
                    'Precursors.Identified': (precursor_col, lambda s: s.astype(str).nunique()),
                    'Proteins.Identified': (protein_col, lambda s: s.astype(str).nunique())
                }
            ).reset_index()
        elif 'Precursors.Identified' in filtered_df.columns and 'Proteins.Identified' in filtered_df.columns:
            grouped = filtered_df.groupby(report_label_col, dropna=False)
            plot_df = grouped[['Precursors.Identified', 'Proteins.Identified']].max().reset_index()
        else:
            msg = (
                "Could not derive precursor/protein counts. "
                "Expected detailed columns (e.g. Precursor.Id and Protein.Group) "
                "or summary columns (Precursors.Identified and Proteins.Identified)."
            )
            return empty_prec, empty_prot, msg, {'display': 'none'}

        def _norm(v):
            s = str(v).strip()
            s = s.split('\\')[-1]
            if s.lower().endswith('.d'):
                s = s[:-2]
            return s

        plot_df['label_key'] = plot_df[report_label_col].astype(str).map(_norm)
        plot_df['Runs'] = plot_df['label_key']
        run_order = None

        # If annotation is uploaded, map labels to annotation Runs
        if annotation_content is not None and annotation_filename is not None:
            try:
                ann_decoded = _decode_upload_content(annotation_content)
                if ann_decoded is None:
                    raise ValueError("Annotation content is empty or invalid")
                if annotation_filename.lower().endswith('.csv'):
                    ann_df = pd.read_csv(io.StringIO(ann_decoded.decode('utf-8')))
                elif annotation_filename.lower().endswith('.tsv') or annotation_filename.lower().endswith('.txt'):
                    ann_df = pd.read_csv(io.StringIO(ann_decoded.decode('utf-8')), sep='\t')
                elif annotation_filename.lower().endswith('.xlsx') or annotation_filename.lower().endswith('.xls'):
                    ann_df = pd.read_excel(io.BytesIO(ann_decoded))
                else:
                    ann_df = None

                if ann_df is not None and 'Runs' in ann_df.columns:
                    run_order = ann_df['Runs'].astype(str).str.strip().tolist()
                    sample_col = None
                    if 'File Name' in ann_df.columns:
                        sample_col = 'File Name'
                    else:
                        for col in ann_df.columns:
                            if col == 'Runs':
                                continue
                            ann_keys = ann_df[col].astype(str).map(_norm)
                            if ann_keys.isin(plot_df['label_key']).any():
                                sample_col = col
                                break

                    if sample_col is None:
                        sample_col = ann_df.columns[0]

                    ann_map = dict(zip(ann_df[sample_col].astype(str).map(_norm), ann_df['Runs'].astype(str)))
                    plot_df['Runs'] = plot_df['label_key'].map(ann_map).fillna(plot_df['Runs'])
            except Exception:
                pass

                # Clean x-axis labels for bar plots.
                plot_df['Runs'] = plot_df['Runs'].astype(str).str.replace('\\', '', regex=False).str.strip()

        # Clean x-axis labels for bar plots.
        plot_df['Runs'] = plot_df['Runs'].astype(str).str.replace('\\', '', regex=False).str.strip()

        # Use Annotation.csv Runs values and order on x-axis when available.
        if run_order:
            clean_order = [str(v).strip().replace('\\', '') for v in run_order if str(v).strip() != '']
            clean_order = list(dict.fromkeys(clean_order))
            if clean_order:
                unmatched = [v for v in plot_df['Runs'].tolist() if v not in clean_order]
                category_order = clean_order + list(dict.fromkeys(unmatched))
                plot_df['Runs'] = pd.Categorical(plot_df['Runs'], categories=category_order, ordered=True)
                plot_df = plot_df.sort_values('Runs')

        plot_df['Precursors.Identified'] = pd.to_numeric(plot_df['Precursors.Identified'], errors='coerce').fillna(0)
        plot_df['Proteins.Identified'] = pd.to_numeric(plot_df['Proteins.Identified'], errors='coerce').fillna(0)

        prec_fig = px.bar(
            plot_df,
            x='Runs',
            y='Precursors.Identified',
            title='Precursors Identified by Runs',
            text='Precursors.Identified',
            color_discrete_sequence=['#2563eb']
        )
        prot_fig = px.bar(
            plot_df,
            x='Runs',
            y='Proteins.Identified',
            title='Proteins Identified by Runs',
            text='Proteins.Identified',
            color_discrete_sequence=['#f97316']
        )

        for fig in [prec_fig, prot_fig]:
            fig.update_traces(
                texttemplate='%{text:.0f}',
                textposition='outside',
                hovertemplate='%{x}<br>%{y:.0f}<extra></extra>'
            )
            fig.update_layout(
                template='plotly_white',
                xaxis_title='Runs',
                yaxis_title='Count',
                margin=dict(l=40, r=10, t=60, b=80),
                xaxis_tickangle=-30,
                autosize=True
            )

        return prec_fig, prot_fig, "", {'display': 'flex'}
    except Exception as e:
        msg = f"Error parsing report file: {str(e)}"
        return empty_prec, empty_prot, msg, {'display': 'none'}


@callback(
    [Output('overall-intensity-boxplot', 'figure'), Output('overall-intensity-message', 'children'), Output('overall-intensity-boxplot', 'style')],
    Input('upload-data', 'contents'),
    State('upload-data', 'filename')
)
def update_overall_intensity_boxplot(contents, filenames):
    empty_fig = go.Figure()
    empty_fig.update_layout(template='plotly_white', margin=dict(l=30, r=20, t=40, b=30))
    hidden_style = {'height': '420px', 'width': '100%', 'display': 'none'}
    shown_style = {'height': '420px', 'width': '100%', 'display': 'block'}

    if contents is None or filenames is None:
        return empty_fig, "Please upload report.unique_genes_matrix.tsv for visualization", hidden_style

    if isinstance(contents, str):
        contents = [contents]
        filenames = [filenames]

    matrix_content = None
    annotation_content = None
    annotation_filename = None

    for c, n in zip(contents, filenames):
        name = str(n).lower()
        if 'report.unique_genes_matrix.tsv' in name:
            matrix_content = c
        elif 'annotation' in name:
            annotation_content = c
            annotation_filename = str(n)

    if matrix_content is None:
        return empty_fig, "Please upload report.unique_genes_matrix.tsv for visualization", hidden_style

    try:
        _, matrix_content_string = matrix_content.split(',')
        matrix_decoded = base64.b64decode(matrix_content_string)
        df_matrix = pd.read_csv(io.StringIO(matrix_decoded.decode('utf-8')), sep='\t', index_col=0)

        # Keep only numeric columns and reshape to long form
        df_numeric = df_matrix.apply(pd.to_numeric, errors='coerce')
        long_df = df_numeric.melt(var_name='Run', value_name='Intensity').dropna(subset=['Intensity'])

        if long_df.empty:
            fig = go.Figure()
            fig.update_layout(template='plotly_white', margin=dict(l=30, r=20, t=40, b=30))
            return fig, "No numeric intensity values found in report.unique_genes_matrix.tsv", hidden_style

        # Keep original intensities and render with a fixed log2 transform.
        long_df['Intensity'] = pd.to_numeric(long_df['Intensity'], errors='coerce')
        long_df = long_df.dropna(subset=['Intensity'])

        if long_df.empty:
            fig = go.Figure()
            fig.update_layout(template='plotly_white', margin=dict(l=30, r=20, t=40, b=30))
            return fig, "No numeric intensity values found in report.unique_genes_matrix.tsv", hidden_style

        y_col = 'DisplayValue'
        y_axis_title = 'Log2(Intensities)'
        hover_label = 'Log2(Intensities)'
        long_df = long_df[long_df['Intensity'] >= 0]
        long_df['DisplayValue'] = np.log2(long_df['Intensity'] + 1)

        if long_df.empty:
            fig = go.Figure()
            fig.update_layout(template='plotly_white', margin=dict(l=30, r=20, t=40, b=30))
            return fig, "No valid non-negative intensity values found for log2 transformation", hidden_style

        # Clean run labels
        long_df['Run'] = long_df['Run'].astype(str).str.split('\\').str[-1].str.replace('\\', '', regex=False).str.strip()

        # If annotation exists, map run labels to annotation Runs values
        if annotation_content is not None and annotation_filename is not None:
            try:
                _, ann_content_string = annotation_content.split(',')
                ann_decoded = base64.b64decode(ann_content_string)

                if annotation_filename.lower().endswith('.csv'):
                    ann_df = pd.read_csv(io.StringIO(ann_decoded.decode('utf-8')))
                elif annotation_filename.lower().endswith('.tsv') or annotation_filename.lower().endswith('.txt'):
                    ann_df = pd.read_csv(io.StringIO(ann_decoded.decode('utf-8')), sep='\t')
                elif annotation_filename.lower().endswith('.xlsx') or annotation_filename.lower().endswith('.xls'):
                    ann_df = pd.read_excel(io.BytesIO(ann_decoded))
                else:
                    ann_df = None

                if ann_df is not None and 'Runs' in ann_df.columns:
                    def _norm(v):
                        return str(v).strip().split('\\')[-1]

                    sample_col = None
                    run_keys = pd.Series(long_df['Run'].unique())
                    for col in ann_df.columns:
                        if col == 'Runs':
                            continue
                        if ann_df[col].astype(str).map(_norm).isin(run_keys).any():
                            sample_col = col
                            break

                    if sample_col is None:
                        sample_col = ann_df.columns[0]

                    ann_map = dict(zip(ann_df[sample_col].astype(str).map(_norm), ann_df['Runs'].astype(str)))
                    long_df['Run'] = long_df['Run'].map(ann_map).fillna(long_df['Run'])
            except Exception:
                pass

        long_df['BaitProtein'] = long_df['Run'].astype(str).str.split('_R').str[0]

        fig = px.box(
            long_df,
            x='Run',
            y=y_col,
            color='BaitProtein',
            points=False,
            title=''
        )
        fig.update_traces(
            customdata=long_df[['Intensity']].to_numpy(),
            hovertemplate=f'Run: %{{x}}<br>Original intensity: %{{customdata[0]:,.3f}}<br>{hover_label}: %{{y:.3f}}<extra></extra>'
        )
        fig.update_layout(
            template='plotly_white',
            xaxis_title='Run',
            yaxis_title=y_axis_title,
            legend_title='Bait Protein',
            margin=dict(l=40, r=20, t=60, b=90),
            xaxis_tickangle=-30
        )
        return fig, "", shown_style
    except Exception as e:
        fig = go.Figure()
        fig.update_layout(template='plotly_white', margin=dict(l=30, r=20, t=40, b=30))
        return fig, f"Error parsing matrix file: {str(e)}", hidden_style


@callback(
    [
        Output('bait-coverage-plot', 'figure'),
        Output('bait-coverage-message', 'children'),
        Output('bait-coverage-plots-row', 'style')
    ],
    Input('upload-data', 'contents'),
    State('upload-data', 'filename')
)
def update_bait_coverage_summary(contents, filenames):
    hidden_style = {'display': 'none'}
    shown_style = {'display': 'flex'}
    empty_fig = go.Figure()
    empty_fig.update_layout(template='plotly_white', margin=dict(l=30, r=20, t=40, b=30))

    if contents is None or filenames is None:
        return empty_fig, "Please upload report.unique_genes_matrix.tsv for coverage summary", hidden_style

    if isinstance(contents, str):
        contents = [contents]
        filenames = [filenames]

    matrix_content = None
    annotation_content = None
    annotation_filename = None
    for c, n in zip(contents, filenames):
        name = str(n).lower()
        if 'report.unique_genes_matrix.tsv' in name:
            matrix_content = c
        elif 'annotation' in name:
            annotation_content = c
            annotation_filename = str(n)

    if matrix_content is None:
        return empty_fig, "Please upload report.unique_genes_matrix.tsv for coverage summary", hidden_style

    try:
        _, matrix_content_string = matrix_content.split(',')
        matrix_decoded = base64.b64decode(matrix_content_string)
        df_matrix = pd.read_csv(io.StringIO(matrix_decoded.decode('utf-8')), sep='\t', index_col=0)

        # Preserve missingness for coverage calculations.
        df_numeric = df_matrix.apply(pd.to_numeric, errors='coerce')

        # Normalize matrix column labels.
        normalized_cols = pd.Index(df_numeric.columns.astype(str).str.split('\\').str[-1].str.replace('\\', '', regex=False).str.strip())

        # Prefer annotation Runs labels when available.
        run_labels = normalized_cols.copy()
        if annotation_content is not None and annotation_filename is not None:
            try:
                _, ann_content_string = annotation_content.split(',')
                ann_decoded = base64.b64decode(ann_content_string)

                if annotation_filename.lower().endswith('.csv'):
                    ann_df = pd.read_csv(io.StringIO(ann_decoded.decode('utf-8')))
                elif annotation_filename.lower().endswith('.tsv') or annotation_filename.lower().endswith('.txt'):
                    ann_df = pd.read_csv(io.StringIO(ann_decoded.decode('utf-8')), sep='\t')
                elif annotation_filename.lower().endswith('.xlsx') or annotation_filename.lower().endswith('.xls'):
                    ann_df = pd.read_excel(io.BytesIO(ann_decoded))
                else:
                    ann_df = None

                if ann_df is not None and 'Runs' in ann_df.columns:
                    sample_col = None
                    for col in ann_df.columns:
                        if col == 'Runs':
                            continue
                        ann_keys = ann_df[col].astype(str).str.split('\\').str[-1].str.replace('\\', '', regex=False).str.strip()
                        if ann_keys.isin(normalized_cols).any():
                            sample_col = col
                            break

                    if sample_col is None:
                        sample_col = ann_df.columns[0]

                    ann_key = ann_df[sample_col].astype(str).str.split('\\').str[-1].str.replace('\\', '', regex=False).str.strip()
                    ann_map = dict(zip(ann_key, ann_df['Runs'].astype(str)))
                    run_labels = pd.Index([ann_map.get(c, c) for c in normalized_cols])
            except Exception:
                pass

        # Infer bait and replicate max from Runs labels.
        col_to_bait = run_labels.str.split('_').str[0]
        replicate_nums = pd.to_numeric(run_labels.str.extract(r'_R(\d+)\s*$')[0], errors='coerce')
        if replicate_nums.notna().any():
            max_reps = int(replicate_nums.max())
        else:
            # Fallback when _R suffix is absent: use maximum observed runs per bait.
            max_reps = int(col_to_bait.value_counts().max()) if len(col_to_bait) > 0 else 1
        max_reps = max(1, max_reps)

        summary_rows = []
        for bait in sorted(pd.unique(col_to_bait)):
            bait_cols = df_numeric.columns[col_to_bait == bait]
            if len(bait_cols) == 0:
                continue

            # Treat only positive numeric values as measured.
            # In many DIA-NN matrices, 0 indicates missing/undetected.
            measured_counts = df_numeric[bait_cols].gt(0).sum(axis=1)
            measured_counts_capped = measured_counts.clip(upper=max_reps)

            row = {
                'BaitProtein': bait,
                'RunsInBait': int(len(bait_cols)),
                'TotalProteins': int(df_numeric.shape[0]),
                'NoMeasurements': int((measured_counts_capped == 0).sum())
            }
            for k in range(max_reps, 0, -1):
                row[f'Meas{k}'] = int((measured_counts_capped == k).sum())
            summary_rows.append(row)

        if not summary_rows:
            return empty_fig, "No bait groups were found in report.unique_genes_matrix.tsv", hidden_style

        summary_df = pd.DataFrame(summary_rows)
        metric_map = {f'Meas{k}': f'{k} measurements' for k in range(max_reps, 0, -1)}
        metric_map['NoMeasurements'] = '0 measurements'

        abs_df = summary_df.melt(
            id_vars=['BaitProtein'],
            value_vars=list(metric_map.keys()),
            var_name='Metric',
            value_name='ProteinCount'
        )
        abs_df['Metric'] = abs_df['Metric'].map(metric_map)

        pct_df = abs_df.merge(summary_df[['BaitProtein', 'TotalProteins']], on='BaitProtein', how='left')
        pct_df['Percent'] = np.where(
            pct_df['TotalProteins'] > 0,
            (pct_df['ProteinCount'] / pct_df['TotalProteins']) * 100,
            0
        )

        combined_fig = px.bar(
            pct_df,
            x='BaitProtein',
            y='ProteinCount',
            color='Metric',
            barmode='group',
            custom_data=['Percent'],
            title=''
        )

        combined_fig.update_traces(
            hovertemplate='Bait: %{x}<br>Category: %{fullData.name}<br>Count: %{y:.0f}<br>Percent: %{customdata[0]:.1f}%<extra></extra>'
        )

        combined_fig.update_layout(
            template='plotly_white',
            xaxis_title='Bait Protein',
            yaxis_title='Protein Count',
            legend_title='Coverage Category',
            margin=dict(l=40, r=20, t=60, b=90),
            xaxis_tickangle=-20
        )

        return combined_fig, "", shown_style
    except Exception as e:
        return empty_fig, f"Error computing bait coverage summary: {str(e)}", hidden_style


@callback(
        Output('pca_plot', 'figure'),
        Input('run-analysis-button', 'n_clicks'),
        [State('upload-data', 'contents'),
         State('upload-data', 'filename'),
         State('method-selector', 'value')],
        prevent_initial_call=True
        )

def update_dimred_plot(n_clicks, contents, filenames, method):
    if contents is None or filenames is None:
        return go.Figure().add_annotation(text="Please upload report.unique_genes_matrix.tsv to view analysis")
    
    if isinstance(contents, str):
        contents = [contents]
        filenames = [filenames]
    
    # Find the unique_genes_matrix file
    matrix_content = None
    annotation_content = None
    
    for content, filename in zip(contents, filenames):
        if 'unique_genes_matrix' in filename.lower():
            matrix_content = content
        elif 'annotation' in filename.lower():
            annotation_content = content
    
    if matrix_content is None:
        return go.Figure().add_annotation(text="report.unique_genes_matrix.tsv not found. Please upload it.")
    
    try:
        # Parse the matrix file
        content_type, content_string = matrix_content.split(',')
        decoded = base64.b64decode(content_string)
        df_matrix = pd.read_csv(io.StringIO(decoded.decode('utf-8')), sep='\t', index_col=0)
        df_matrix = df_matrix.fillna(0)

        # Build sample x feature matrix and apply method-agnostic preprocessing.
        # This improves tSNE/UMAP behavior on high-dynamic-range proteomics values.
        sample_matrix = df_matrix.T.apply(pd.to_numeric, errors='coerce').fillna(0.0)
        n_samples = sample_matrix.shape[0]

        if n_samples < 2:
            return go.Figure().add_annotation(text="Need at least 2 samples for dimensionality reduction")

        # Drop zero-variance features to reduce noise and numerical instability.
        feature_var = sample_matrix.var(axis=0)
        sample_matrix = sample_matrix.loc[:, feature_var > 0]
        if sample_matrix.shape[1] < 2:
            return go.Figure().add_annotation(text="Not enough informative features after filtering")

        # Log-transform positive intensities (common for proteomics) then z-score features.
        if (sample_matrix.values >= 0).all():
            sample_matrix = np.log1p(sample_matrix)
        X = StandardScaler(with_mean=True, with_std=True).fit_transform(sample_matrix)

        # Denoise very high-dimensional matrices before nonlinear embeddings.
        # This tends to make UMAP/tSNE more stable and biologically meaningful.
        X_nonlinear = X
        if X.shape[1] > 50 and n_samples > 2:
            pca_pre = PCA(n_components=min(50, n_samples - 1, X.shape[1]))
            X_nonlinear = pca_pre.fit_transform(X)
        
        # Parse annotation file if available
        annotation_df = None
        if annotation_content is not None:
            try:
                content_type, content_string = annotation_content.split(',')
                decoded = base64.b64decode(content_string)
                annotation_df = pd.read_csv(io.StringIO(decoded.decode('utf-8')))
            except Exception as e:
                print(f"Warning: Could not parse annotation file: {e}")
        
        # Ensure we have at least 2 samples for 2D embedding
        if n_samples < 2:
            return go.Figure().add_annotation(text="Matrix has fewer than 2 samples")
        
        # Perform dimensionality reduction based on selected method
        result_2d = None
        method_name = ""
        axis_labels = ["Dim 1", "Dim 2"]
        
        if method == 'pca':
            method_name = "PCA Analysis"
            n_components = min(2, n_samples, X.shape[1])
            pca = PCA(n_components=n_components)
            result_2d = pca.fit_transform(X)
            var_exp = pca.explained_variance_ratio_
            axis_labels = [f"PC1 ({var_exp[0]*100:.1f}%)", f"PC2 ({var_exp[1]*100:.1f}%)"] if len(var_exp) > 1 else ["PC1", "PC2"]
            
        elif method == 'tsne':
            method_name = "tSNE Analysis"
            perplexity = min(30, max(2, n_samples // 3))
            if perplexity >= n_samples:
                perplexity = max(1, n_samples - 1)
            tsne = TSNE(
                n_components=2,
                random_state=42,
                perplexity=perplexity,
                init='pca',
                learning_rate='auto'
            )
            result_2d = tsne.fit_transform(X_nonlinear)
            axis_labels = ["tSNE 1", "tSNE 2"]
            
        elif method == 'umap':
            method_name = "UMAP Analysis"
            n_neighbors = min(15, max(2, n_samples - 1))
            reducer = umap.UMAP(
                n_components=2,
                random_state=42,
                n_neighbors=n_neighbors,
                min_dist=0.3,
                metric='cosine',
                n_epochs=500
            )
            result_2d = reducer.fit_transform(X_nonlinear)
            axis_labels = ["UMAP 1", "UMAP 2"]
        
        # Ensure we have 2D result
        if result_2d.shape[1] < 2:
            result_2d = np.column_stack([result_2d[:, 0], np.zeros(result_2d.shape[0])])
        
        # Create dataframe with results
        result_df = pd.DataFrame(
            data=result_2d[:, :2],
            columns=['Dim1', 'Dim2']
        )
        result_df['Sample'] = df_matrix.columns
        result_df['Sample_Label'] = result_df['Sample'].str.split('\\').str[-1]
        
        # Add Run group from annotation if available.
        run_group_col = None
        if annotation_df is not None:
            if 'Run' in annotation_df.columns:
                run_group_col = 'Run'
            elif 'Runs' in annotation_df.columns:
                run_group_col = 'Runs'

        if annotation_df is not None and run_group_col is not None:
            sample_id_col = None
            for col in annotation_df.columns:
                if any(sample in annotation_df[col].astype(str).values for sample in df_matrix.columns):
                    sample_id_col = col
                    break
            
            if sample_id_col is None:
                annotation_df_reset = annotation_df.reset_index()
                sample_id_col = annotation_df_reset.columns[0]
                annotation_df = annotation_df_reset
            
            run_map = {}
            for idx, row in annotation_df.iterrows():
                sample_id = str(row[sample_id_col]).strip()
                run_val = str(row[run_group_col]).strip()
                run_group = re.sub(r'_R\d+.*$', '', run_val).strip()
                run_map[sample_id] = run_group if run_group != '' else run_val
            
            result_df['Run_Group'] = result_df['Sample'].map(run_map).fillna('Unknown')
        else:
            result_df['Run_Group'] = 'Default'
        
        # Create scatter plot
        fig = px.scatter(
            result_df,
            x='Dim1',
            y='Dim2',
            color='Run_Group',
            hover_data={'Sample_Label': True, 'Run_Group': True, 'Dim1': ':.3f', 'Dim2': ':.3f'},
            title=f'{method_name} (Colored by Run Group)',
            labels={'Dim1': axis_labels[0], 'Dim2': axis_labels[1]}
        )
        
        fig.update_traces(marker=dict(size=10, line=dict(width=2, color='DarkSlateGrey')))
        fig.update_layout(
            hovermode='closest',
            template='plotly_white',
            font=dict(size=12),
            legend=dict(title='Run Group'),
            autosize=True,
            margin=dict(l=40, r=20, t=60, b=40)
        )
        
        return fig
        
    except Exception as e:
        return go.Figure().add_annotation(text=f"Error: {str(e)}")


@callback(
        Output('dda-pca-plot', 'figure'),
        Input('dda-run-analysis-button', 'n_clicks'),
        [State('upload-data-dda-explore', 'contents'),
         State('upload-data-dda-explore', 'filename'),
         State('dda-method-selector', 'value')],
        prevent_initial_call=True
        )
def update_dda_dimred_plot(n_clicks, contents, filenames, method):
    if contents is None or filenames is None:
        return go.Figure().add_annotation(text='Please upload PRIME_format_output.csv to view analysis')

    file_map = _get_dda_uploaded_files(contents, filenames)
    if file_map is None or file_map.get('prime') is None:
        return go.Figure().add_annotation(text='PRIME_format_output.csv not found. Please upload it.')

    try:
        prime_content, prime_filename = file_map['prime']
        prime_decoded = _decode_upload_content(prime_content)
        if prime_decoded is None:
            return go.Figure().add_annotation(text='PRIME_format_output.csv content is empty or invalid')

        # PRIME_format_output.csv has matrix format like report.unique_genes_matrix.tsv.
        prime_text = prime_decoded.decode('utf-8', errors='replace')
        df_matrix = pd.read_csv(io.StringIO(prime_text), sep=None, engine='python', index_col=0)
        df_matrix = df_matrix.fillna(0)

        sample_matrix = df_matrix.T.apply(pd.to_numeric, errors='coerce').fillna(0.0)
        n_samples = sample_matrix.shape[0]

        if n_samples < 2:
            return go.Figure().add_annotation(text='Need at least 2 samples for dimensionality reduction')

        feature_var = sample_matrix.var(axis=0)
        sample_matrix = sample_matrix.loc[:, feature_var > 0]
        if sample_matrix.shape[1] < 2:
            return go.Figure().add_annotation(text='Not enough informative features after filtering')

        if (sample_matrix.values >= 0).all():
            sample_matrix = np.log1p(sample_matrix)
        X = StandardScaler(with_mean=True, with_std=True).fit_transform(sample_matrix)

        X_nonlinear = X
        if X.shape[1] > 50 and n_samples > 2:
            pca_pre = PCA(n_components=min(50, n_samples - 1, X.shape[1]))
            X_nonlinear = pca_pre.fit_transform(X)

        annotation_df = None
        if file_map.get('annotation') is not None:
            try:
                annotation_content, annotation_filename = file_map['annotation']
                annotation_df = _read_uploaded_csv(annotation_content, annotation_filename)
            except Exception:
                annotation_df = None

        result_2d = None
        method_name = ''
        axis_labels = ['Dim 1', 'Dim 2']

        if method == 'pca':
            method_name = 'PCA Analysis'
            n_components = min(2, n_samples, X.shape[1])
            pca = PCA(n_components=n_components)
            result_2d = pca.fit_transform(X)
            var_exp = pca.explained_variance_ratio_
            axis_labels = [f"PC1 ({var_exp[0]*100:.1f}%)", f"PC2 ({var_exp[1]*100:.1f}%)"] if len(var_exp) > 1 else ['PC1', 'PC2']
        elif method == 'tsne':
            method_name = 'tSNE Analysis'
            perplexity = min(30, max(2, n_samples // 3))
            if perplexity >= n_samples:
                perplexity = max(1, n_samples - 1)
            tsne = TSNE(
                n_components=2,
                random_state=42,
                perplexity=perplexity,
                init='pca',
                learning_rate='auto'
            )
            result_2d = tsne.fit_transform(X_nonlinear)
            axis_labels = ['tSNE 1', 'tSNE 2']
        elif method == 'umap':
            method_name = 'UMAP Analysis'
            n_neighbors = min(15, max(2, n_samples - 1))
            reducer = umap.UMAP(
                n_components=2,
                random_state=42,
                n_neighbors=n_neighbors,
                min_dist=0.3,
                metric='cosine',
                n_epochs=500
            )
            result_2d = reducer.fit_transform(X_nonlinear)
            axis_labels = ['UMAP 1', 'UMAP 2']
        else:
            method_name = 'PCA Analysis'
            pca = PCA(n_components=2)
            result_2d = pca.fit_transform(X)
            axis_labels = ['PC1', 'PC2']

        if result_2d.shape[1] < 2:
            result_2d = np.column_stack([result_2d[:, 0], np.zeros(result_2d.shape[0])])

        result_df = pd.DataFrame(data=result_2d[:, :2], columns=['Dim1', 'Dim2'])

        def _norm_run(v):
            s = str(v).strip().split('\\')[-1]
            if s.lower().endswith('.d'):
                s = s[:-2]
            match = re.match(r'^(.*?_R\d+)', s)
            if match is not None:
                s = match.group(1)
            return s

        sample_labels = pd.Index(df_matrix.columns.astype(str).map(_norm_run))
        result_df['Sample'] = sample_labels
        result_df['Sample_Label'] = result_df['Sample']

        run_group_col = None
        if annotation_df is not None:
            if 'Run' in annotation_df.columns:
                run_group_col = 'Run'
            elif 'Runs' in annotation_df.columns:
                run_group_col = 'Runs'

        if annotation_df is not None and run_group_col is not None:
            sample_col = None
            run_keys = pd.Series(sample_labels.unique())
            for col in annotation_df.columns:
                if col == run_group_col:
                    continue
                if annotation_df[col].astype(str).map(_norm_run).isin(run_keys).any():
                    sample_col = col
                    break

            if sample_col is None:
                sample_col = annotation_df.columns[0]

            run_map = {}
            for _, row in annotation_df.iterrows():
                sample_id = _norm_run(row[sample_col])
                run_val = _norm_run(row[run_group_col])
                run_group = re.sub(r'_R\d+.*$', '', run_val).strip()
                run_map[sample_id] = run_group if run_group != '' else run_val

            result_df['Run_Group'] = result_df['Sample'].map(run_map).fillna('Unknown')
        else:
            result_df['Run_Group'] = 'Default'

        fig = px.scatter(
            result_df,
            x='Dim1',
            y='Dim2',
            color='Run_Group',
            hover_data={'Sample_Label': True, 'Run_Group': True, 'Dim1': ':.3f', 'Dim2': ':.3f'},
            title=f'{method_name} (Colored by Run Group)',
            labels={'Dim1': axis_labels[0], 'Dim2': axis_labels[1]}
        )
        fig.update_traces(marker=dict(size=10, line=dict(width=2, color='DarkSlateGrey')))
        fig.update_layout(
            hovermode='closest',
            template='plotly_white',
            font=dict(size=12),
            legend=dict(title='Run Group'),
            autosize=True,
            margin=dict(l=40, r=20, t=60, b=40)
        )

        return fig
    except Exception as e:
        return go.Figure().add_annotation(text=f'Error: {str(e)}')


