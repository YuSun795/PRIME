# Import packages
import dash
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
import functions as func


# Incorporate data
df = pd.read_csv('https://raw.githubusercontent.com/plotly/datasets/master/gapminder2007.csv')
dash.register_page(__name__)

layout = [
    html.Nav(className='navbar navbar-expand-md navbar-default', children=[
        html.Div(className='container-fluid', children=[
            html.A(className='navbar-brand',href='/', children=[
                html.Img(className='custom-image', src='/assets/PRIME_logo.png', height='50px')]),
        html.Div(id='navbar-collapse-856330', className='collapse navbar-collapse', children=[
            html.Ul(className='nav navbar-nav nav-underline', children=[
                html.Li(className='nav-item', children=[
                    html.A(className='nav-link', href='/', children=[
                        DashIconify(icon="mdi-light:home",width=30, height=30, rotate=0),
                        'Homepage'
                    ])
                ]),
                html.Li(className='nav-item', children=[
                    html.A(className='nav-link', href='explore', children=[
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
                    html.A(className='nav-link active', href='results', children=[
                        DashIconify(icon="stash:search-results-solid",width=30,  height=30, rotate=0),
                        'Show Results'
                    ])
                ]),
                html.Li(className='nav-item', children=[
                    html.A(className='nav-link', href='functional', children=[
                        DashIconify(icon="mdi:chart-box-outline",width=30,  height=30, rotate=0),
                        'Functional Profiling'
                    ])
                ]),
                html.Li(className='nav-item', children=[
                    html.A(className='nav-link', href='network', children=[
                        DashIconify(icon="mdi:graph-outline",width=30,  height=30, rotate=0),
                        'Protein Network'
                    ])
                ]),
                html.Li(className='nav-item', children=[
                    html.A(className='nav-link', href='dda', children=[
                        DashIconify(icon="mdi:flask-outline",width=30,  height=30, rotate=0),
                        'DDA data preparation'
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
        html.Div(dbc.Container([
            dcc.Tabs([
                dcc.Tab(label='Results Overview', children=[
                    dbc.Row([
                        dbc.Col(dbc.Card([
                        dbc.CardHeader("Upload Result File"),
                        dbc.CardBody([
                        dcc.Upload(
                                    id='upload-result',
                                    children=html.Div([
                                        "Please upload the PRIME Results:\n"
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
                                html.Div(id='output-data-upload_results'),
                        ])
                    ]), width=4),
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Adjust Cutoffs"),
                        dbc.CardBody([
                            dmc.RadioGroup(
                                    children=dmc.Group([dmc.Radio(l, value=k) for k, l in [["pval", "Raw p value"], ["adjpval", "Adjusted p value"]]], my=10),
                                    id="radiogroup-pval",
                                    value="adjpval",
                                    label="Draw Volcano Plot based on:",
                                    mb=10,
                                ),   
                            dmc.NumberInput(
                                id="pvalue-input",
                                label="Set p-value cutoff:",
                                min=0,
                                max=1,
                                step=0.01,
                                value=0.05,
                                style={"marginTop": "10px"}
                            ),
                            dmc.NumberInput(
                                id="foldchange-input",
                                label="Set log2FC cutoff:",
                                min=0,
                                step=0.1,
                                value=1.5,
                                style={"marginTop": "10px"}
                            ),
                            dmc.NumberInput(
                                id="precursor-input",
                                label="Set precursor cutoff:",
                                min=0,
                                step=1,
                                value=8,
                                style={"marginTop": "10px"}
                            )
                        ]),
                    ]), width=4),
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Label Proteins"),
                        dbc.CardBody([
                            dmc.MultiSelect(
                                id="protein_name",
                                label="Protein Names",
                                data=[],
                                placeholder="Protein Names",
                                limit=10,
                                searchable=True,
                                nothingFoundMessage="Protein name not found",
                            ),
                            dmc.MultiSelect(
                                id="uniprot_id",
                                label="UniProt IDs",
                                data=[],
                                placeholder="UniProt IDs",
                                limit=10,
                                searchable=True,
                                nothingFoundMessage="Uniport ID not found",
                            )
                        ]),
                        dbc.CardHeader("Upload Label Protein List"),
                        dbc.CardBody([
                        dcc.Upload(
                                    id='upload-protein-label',
                                    children=html.Div([
                                        "Please upload the list of proteins that you want to label:\n"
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
                            dbc.Card([
                        dbc.CardHeader("Proteins that you want to label in the volcano plot:"),
                        dbc.CardBody([
                            dmc.Textarea(
                                id='label_proteins',
                                value='',
                                )])
                    ]),
                        ])
                    ]), width=4)
                    ]),
                    dbc.Row([
                        dbc.Col(
                            html.Div(dmc.Button("Apply", id='btn_result_update',
                                       variant="gradient",
                                       gradient={"from": "teal", "to": "blue", "deg": 60},
                                       fullWidth=True), style={"margin": "15px"}),
                            width={'size': 8, 'offset': 4}),
                    ]),
                    dbc.Row([
                        dbc.Col(dbc.Card([
                        dbc.CardHeader("Volcano Plot"),
                        dbc.CardBody([
                            dmc.Button(
                            "Download Plot",
                            id="download_plot_result",
                            leftSection=DashIconify(icon="tabler:chart-scatter"),
                            variant="gradient",
                            gradient={"from": "teal", "to": "lime", "deg": 105}
                        ),
                        dcc.Download(id="download-plot_result"),
                        dmc.Button(
                            "Download Network Table",
                            id="download_table_result",
                            leftSection=DashIconify(icon="tabler:chart-scatter"),
                            variant="gradient",
                            gradient={"from": "teal", "to": "lime", "deg": 105},
                            style={"marginLeft": "10px"}
                        ),
                        dcc.Download(id="download-table_result"),
                        dcc.Graph(id="processed_volcano_result")
                        ])
                    ]), width=12)
                    ])
                ])])
        ]))]

@callback(
    Output(f'output-data-upload_results', 'children'),
    Output("protein_name", "data"),
    Output("uniprot_id", "data"),
    Input(f'upload-result', 'contents'),
    State(f'upload-result', 'filename'),
    prevent_initial_call=True
)
def update_output(contents, filenames):
    func.cleanup_tmp()
    if contents:
        checkbox_out, protein_options, uniport_options = func.handle_upload_result(contents, filenames)
        return checkbox_out, protein_options,uniport_options
    return None, None, None

@callback(
    Output(f'label_proteins', 'value'),
    Input(f'upload-protein-label', 'contents'),
    State(f'upload-protein-label', 'filename'),
    prevent_initial_call=True
)
def update_output_label_protein(contents, filenames):
    if contents:
        label_proteins = func.handle_upload_result_label_protein(contents, filenames)
        return label_proteins
    return None

@callback(
    Output('processed_volcano_result', 'figure',allow_duplicate=True),
    Input('btn_result_bait', 'n_clicks'),
    State('baits_result', 'value'),
    State('baits_result', 'children'),
    prevent_initial_call=True,
)

def update_plot(n_clicks,selected_bait,baits):
    if n_clicks is None:
        raise PreventUpdate
    baits_value = []
    for i in range(len(baits['props']['children'])):
        baits_value.append(baits['props']['children'][i]['props']['label'])
    savename = "_".join(sorted(baits_value)) + "_results.csv"
    psm_cutoff=5
    fig = func.processed_volcano(selected_bait,psm_cutoff,savename)
    return fig

@callback(
    Output('processed_volcano_result', 'figure',allow_duplicate=True),
    Input('btn_result_update', 'n_clicks'),
    State('baits_result', 'children'),
    State('baits_result', 'value'),
    State('radiogroup-pval', 'value'),
    State('pvalue-input', 'value'),
    State('foldchange-input', 'value'),
    State('precursor-input', 'value'),
    State('protein_name', 'value'),
    State('uniprot_id', 'value'),
    State('label_proteins', 'value'),
    prevent_initial_call=True,
)

def update_plot_cutoff(n_clicks,baits,selected_bait,pvalue_type, pval_cutoff, foldchange_cutoff, precursor_cutoff,protein_name, uniprot_id, label_proteins):
    if n_clicks is None:
        raise PreventUpdate
    else:
        baits_value = []
        for i in range(len(baits['props']['children'])):
            baits_value.append(baits['props']['children'][i]['props']['label'])
        savename = "_".join(sorted(baits_value)) + "_results.csv"
        fig = func.update_volcano(savename,selected_bait,pvalue_type, pval_cutoff, foldchange_cutoff, precursor_cutoff,protein_name, uniprot_id, label_proteins)
        return fig
    
@callback(
    Output('download-plot_result', 'data'),
    Input('download_plot_result', 'n_clicks'),
    State('baits_result', 'value'),
    prevent_initial_call=True,
)

def download_plot(n_clicks,bait):
    if n_clicks is None:
        raise PreventUpdate
    return dcc.send_file(os.path.join(os.path.dirname(os.path.dirname(__file__)), f"Results/{bait}_modified.html"))

@callback(
    Output('download-table_result', 'data'),
    Input('download_table_result', 'n_clicks'),
    State('baits_result', 'value'),
    prevent_initial_call=True,
)

def download_table(n_clicks,bait):
    if n_clicks is None:
        raise PreventUpdate
    return dcc.send_file(os.path.join(os.path.dirname(os.path.dirname(__file__)), f"Results/{bait}_network.csv"))