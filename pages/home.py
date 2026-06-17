# Import packages
import dash
from dash import Dash, html, dash_table, dcc, callback, Output, Input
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

# Incorporate data
df = pd.read_csv('https://raw.githubusercontent.com/plotly/datasets/master/gapminder2007.csv')
dash.register_page(__name__,path='/')

layout = [
    html.Nav(className='navbar navbar-expand-md navbar-default', children=[
        html.Div(className='container-fluid', children=[
            html.A(className='navbar-brand',href='/', children=[
                html.Img(className='custom-image', src='/assets/PRIME_logo.png', height='50px')]),
        html.Div(id='navbar-collapse-856330', className='collapse navbar-collapse', children=[
            html.Ul(className='nav navbar-nav nav-underline', children=[
                html.Li(className='nav-item', children=[
                    html.A(className='nav-link active', href='/', children=[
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
                    html.A(className='nav-link', href='results', children=[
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
    html.Div(className='content-container', children=[
        html.Div(style={'textAlign': 'center', 'marginTop': '30px'}, children=[
            html.Img(src='/assets/PRIME_logo_horizontal.png', style={'width': '50%'})
        ]),
        html.H2('Welcome to YuLab Proteomics Data Analysis Platform', className='text-center',
                style={'marginTop': '40px'},),
        html.Div(className='description-container',
                style={'textAlign': 'center','marginTop': '40px', 'fontSize': '20px', 'marginBottom': '40px'},
                children=[
            html.P('This is a web-based platform for analyzing proteomics data.'),
            html.P('It provides a user-friendly interface for data exploration, processing, and visualization.'),
            html.P('You can upload your data, perform various analyses, and generate reports.'),
            html.Img(src='/assets/PRIME.png', style={'marginTop': '40px', 'maxWidth': '80%'}),
        ]),
    ])
]
