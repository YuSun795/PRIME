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
        dbc.Row([dbc.Row([
                    # Upload Data Card
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Upload Data"),
                        dbc.CardBody([
                        dcc.Upload(
                                    id='upload-data',
                                    children=html.Div([
                                        "Please upload the DIA-NN Results:\n"
                                        "1. Report.tsv\n"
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

                    # Sample Configuration Table
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Annotation Table"),
                        dbc.CardBody([
                            dash_table.DataTable(
                                id='sample-config-table',
                                columns=[],
                                data=[],
                                editable=True,
                                style_cell={'textAlign': 'left', 'padding': '10px', 'fontSize': '12px'},
                                style_header={'fontWeight': 'bold', 'backgroundColor': '#f8f9fa', 'borderBottom': '2px solid #dee2e6'},
                                style_table={'maxHeight': '400px', 'overflowY': 'auto'}
                            )
                        ])
                    ]), width=8),
                ], className='mb-4')]),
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
                                config={'responsive': True}
                            )
                        ])
                    ]), width=8),
                ], className='mb-4')
    ])
]


def parse_contents(contents, filename):
    content_type, content_string = contents.split(',')
    try:
        if 'report.unique_genes_matrix.tsv' in filename :
            message = 'Unique Genes Matrix File Uploaded'
        elif 'report.tsv' in filename:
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
    elif 'Annotation' in filename or 'annotation' in filename:
        try:
            content_type, content_string = contents.split(',')
            decoded = base64.b64decode(content_string)
            if filename.endswith('.xls') or filename.endswith('.xlsx'):
                df = pd.read_excel(io.BytesIO(decoded))
            elif filename.endswith('.csv'):
                df = pd.read_csv(io.StringIO(decoded.decode('utf-8')))
            elif filename.endswith('.tsv') or filename.endswith('.txt'):
                df = pd.read_csv(io.StringIO(decoded.decode('utf-8')), sep='\t')
            else:
                return html.Div("Unsupported file type.")
            return ITable(id="my_dataframe", df=df)
        except Exception as e:
            return html.Div(f"Error parsing file: {str(e)}")

@callback(
        Output('processed_table', 'children'),
        Input('upload-data', 'contents'),
        State('upload-data', 'filename')
        )

def update_output(contents, filenames):
    if contents is not None:
        if isinstance(contents, str):
            contents = [contents]
            filenames = [filenames]
        children_upload_data = [checkbox_table(c, n) for c, n in zip(contents, filenames)]
        return children_upload_data
    else:
        return None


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


@callback(
        [Output('sample-config-table', 'columns'), Output('sample-config-table', 'data')],
        Input('upload-data', 'contents'),
        State('upload-data', 'filename')
        )

def update_sample_config_table(contents, filenames):
    if contents is None or filenames is None:
        return [], []
    
    if isinstance(contents, str):
        contents = [contents]
        filenames = [filenames]
    
    # Find the annotation file
    annotation_content = None
    annotation_filename = None
    for content, filename in zip(contents, filenames):
        if 'annotation' in filename.lower():
            annotation_content = content
            annotation_filename = filename
            break
    
    if annotation_content is None:
        return [], []
    
    try:
        # Parse the annotation file
        content_type, content_string = annotation_content.split(',')
        decoded = base64.b64decode(content_string)
        
        # Determine file type and parse accordingly
        if annotation_filename.endswith('.csv'):
            annotation_df = pd.read_csv(io.StringIO(decoded.decode('utf-8')))
        elif annotation_filename.endswith('.tsv') or annotation_filename.endswith('.txt'):
            annotation_df = pd.read_csv(io.StringIO(decoded.decode('utf-8')), sep='\t')
        elif annotation_filename.endswith('.xlsx') or annotation_filename.endswith('.xls'):
            annotation_df = pd.read_excel(io.BytesIO(decoded))
        else:
            return [], []
        
        # Create columns dynamically based on annotation dataframe columns
        columns = [{'name': col, 'id': col, 'editable': True} for col in annotation_df.columns]
        
        # Convert dataframe to list of dictionaries for table data
        data = annotation_df.to_dict('records')
        
        return columns, data
        
    except Exception as e:
        print(f"Error reading annotation file: {str(e)}")
        return [], []