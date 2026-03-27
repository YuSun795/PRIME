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

layout = [
    html.Nav(className='navbar navbar-expand-md navbar-default', children=[
        html.Div(className='container-fluid', children=[
            html.A(className='navbar-brand',href='/', children=[
                html.Img(className='custom-image', src='/assets/YuLabModern.png', height='50px')]),
        html.Div(id='navbar-collapse-856330', className='collapse navbar-collapse', children=[
            html.Ul(className='nav navbar-nav nav-underline', children=[
                html.Li(className='nav-item', children=[
                    html.A(className='nav-link', href='/', children=[
                        DashIconify(icon="mdi-light:home",width=30, height=30, rotate=0),
                        'Homepage'
                    ])
                ]),
                html.Li(className='nav-item', children=[
                    html.A(className='nav-link active', href='explore', children=[
                        DashIconify(icon="fluent-mdl2:explore-data",width=30, height=30, rotate=0),
                        'Explore Data'
                    ])
                ]),
                    dbc.DropdownMenu(
                    label=html.Span([
                        DashIconify(icon="uim:process", width=30, height=30, rotate=0, style={"marginRight": "8px"}),
                        "Process Data"
                    ]),
                    color="light", 
                    className="nav-item",
                    toggle_class_name="dropdown-toggle",
                    children=[
                        dbc.DropdownMenuItem("Normal IP DIA-NN Data Process", href="normal"),
                        dbc.DropdownMenuItem("Condition Comparison DIA-NN Data Process", href="cond"),
                        dbc.DropdownMenuItem("Whole Proteomics DIA-NN Data Process", href="whole"),
                    ],
                    nav=True,
                    in_navbar=True,
                    direction="down"
                ),
                html.Li(className='nav-item', children=[
                    html.A(className='nav-link', href='results', children=[
                        DashIconify(icon="stash:search-results-solid",width=30,  height=30, rotate=0),
                        'Show Results'
                    ])
                ]),
                html.Li(className='nav-item', children=[
                    html.A(className='nav-link', href='document', children=[
                        DashIconify(icon="basil:document-outline",width=30,  height=30, rotate=0),
                        'Documents'
                    ])
                ])
            ])
        ])])]),
    html.Div(className='container', children=[
        dbc.Row([
                    # Upload Data Card
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Upload Data"),
                        dbc.CardBody([
                        dcc.Upload(
                                    id='upload-data',
                                    children=html.Div([
                                        "Please upload the DIA-NN Results:\n"
                                        "1. report.stats.tsv\n"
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

                    # Overall intensity box plot
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Overall Intensity Distribution (Log10 Tranformed)"),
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
                    ]), width=8),
                ], className='g-3 mb-4'),
        dbc.Row([
                    # report.stats.tsv Summary
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Report Stats Overview"),
                        dbc.CardBody([
                            html.Div(
                                "Please upload report.stats.tsv for visualization",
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
]


def parse_contents(contents, filename):
    content_type, content_string = contents.split(',')
    try:
        if 'report.unique_genes_matrix.tsv' in filename :
            message = 'Unique Genes Matrix File Uploaded'
        elif 'report.stats.tsv' in filename:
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
    elif filename.lower() == 'report.stats.tsv' or 'report.stats.tsv' in filename.lower():
        try:
            content_type, content_string = contents.split(',')
            decoded = base64.b64decode(content_string)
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

    return html.Div("Please upload report.stats.tsv to preview the report file.", style={'color': '#666'})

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
        return empty_prec, empty_prot, "Please upload report.stats.tsv for visualization", {'display': 'none'}

    if isinstance(contents, str):
        contents = [contents]
        filenames = [filenames]

    report_content = None
    annotation_content = None
    annotation_filename = None

    for c, n in zip(contents, filenames):
        name = str(n).lower()
        if name == 'report.stats.tsv' or 'report.stats.tsv' in name:
            report_content = c
        elif 'annotation' in name:
            annotation_content = c
            annotation_filename = str(n)

    if report_content is None:
        return (
            empty_prec,
            empty_prot,
            "Please upload report.stats.tsv for visualization",
            {'display': 'none'}
        )

    try:
        _, report_content_string = report_content.split(',')
        report_decoded = base64.b64decode(report_content_string)
        report_df = pd.read_csv(io.StringIO(report_decoded.decode('utf-8')), sep='\t')

        required_cols = ['Precursors.Identified', 'Proteins.Identified']
        missing = [c for c in required_cols if c not in report_df.columns]
        if missing:
            msg = f"Missing columns in report.stats.tsv: {', '.join(missing)}"
            return empty_prec, empty_prot, msg, {'display': 'none'}

        # Determine a row label column in report.stats.tsv
        report_label_col = None
        for col in ['Run', 'Runs', 'File.Name', 'FileName', 'Name']:
            if col in report_df.columns:
                report_label_col = col
                break
        if report_label_col is None:
            report_label_col = report_df.columns[0]

        plot_df = report_df[[report_label_col, 'Precursors.Identified', 'Proteins.Identified']].copy()

        def _norm(v):
            s = str(v).strip()
            s = s.split('\\')[-1]
            return s

        plot_df['label_key'] = plot_df[report_label_col].astype(str).map(_norm)
        plot_df['Runs'] = plot_df['label_key']

        # If annotation is uploaded, map labels to annotation Runs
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
        msg = f"Error parsing report.stats.tsv: {str(e)}"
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

        # log10 transform with pseudocount
        long_df['Log10Intensity'] = np.log10(long_df['Intensity'].clip(lower=0) + 1)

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

        long_df['BaitProtein'] = long_df['Run'].astype(str).str.split('_').str[0]

        fig = px.box(
            long_df,
            x='Run',
            y='Log10Intensity',
            color='BaitProtein',
            points=False,
            title=''
        )
        fig.update_layout(
            template='plotly_white',
            xaxis_title='Run',
            yaxis_title='log10(Intensity + 1)',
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
        
        # Add Run group from annotation if available
        if annotation_df is not None and 'Runs' in annotation_df.columns:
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
                if 'Runs' in row:
                    runs_val = str(row['Runs']).strip()
                    run_group = runs_val.split('_')[0] if '_' in runs_val else runs_val
                    run_map[sample_id] = run_group
            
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


