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

# Incorporate data
df = pd.read_csv('https://raw.githubusercontent.com/plotly/datasets/master/gapminder2007.csv')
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

                    # Select Parameters Card
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Select Your Parameters"),
                        dbc.CardBody([
                            dbc.InputGroup([
                                dbc.Label("Median Filter Cutoff (%)", html_for="median_filter",style={'marginRight': '3%', 'width':'67%'}),
                                dbc.Input(id="median_filter", type="number", min=0, max=100, value=50,style={
                                                                                                            'width': '30%',
                                                                                                            'borderWidth': '1px',
                                                                                                            'borderRadius': '5px',
                                                                                                            'textAlign': 'center'
                                                                                                        })
                            ], className='mt-2'),
                            dbc.InputGroup([
                                dbc.Label("Allowed Missing Value", html_for="allow_nas",style={'marginRight': '3%', 'width':'67%'}),
                                dbc.Input(id="allow_nas", type="number", min=0, max=4, value=1,style={
                                                                                                            'width': '30%',
                                                                                                            'borderWidth': '1px',
                                                                                                            'borderRadius': '5px',
                                                                                                            'textAlign': 'center'
                                                                                                        })
                            ], className='mt-2')
                        ])
                    ]), width=4),

                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Select Your Baits"),
                        dbc.CardBody([
                            html.Div(id='checkbox_ui_output', className='mt-3')
                        ])
                    ]), width=4),
                ], className='mb-4')]),
        dbc.Row([
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Volcano Plot"),
                        dbc.CardBody([
                            dcc.Graph(id="processed_volcano")
                        ])
                    ]), width=6),

                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Table"),
                        dbc.CardBody([
                            html.Div(id='processed_table', className='mt-3')
                        ])
                    ]), width=6),
                ])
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