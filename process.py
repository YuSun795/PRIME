# Import packages
import dash
from dash import html, dcc, callback, Output, Input, State
from dash.exceptions import PreventUpdate
import dash_mantine_components as dmc
from dash_iconify import DashIconify
import pandas as pd
import dash_bootstrap_components as dbc
import functions as func
import os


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
                        dbc.DropdownMenuItem("Condition Comparison DIA-NN Data Process", href="/cond"),
                        dbc.DropdownMenuItem("Whole Proteomics DIA-NN Data Process", href="/whole"),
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
    html.Div(dbc.Container([
        # Tab Navigation
        dcc.Tabs(id='Tabs',value='tab1',children=[
            dcc.Tab(value='tab1',label='Normal IP DIA-NN Data Process', children=[
                dbc.Row([
                    # Upload Data Card
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Upload Data"),
                        dbc.CardBody([
                        dcc.Upload(
                                    id='upload-data_normal',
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
                                html.Div(id='output-data-upload_normal'),
                        ])
                    ]), width=4),

                    # Select Parameters Card
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Select Your Parameters"),
                        dbc.CardBody([
                            dbc.InputGroup([
                                dbc.Label("Median Filter Cutoff (%)", html_for="median_filter"),
                                dmc.HoverCard(
                                    children=[
                                        dmc.HoverCardTarget(DashIconify(icon="mdi:question-mark-circle",width=30, height=22, rotate=0,color='#3385ff')),
                                        dmc.HoverCardDropdown(dmc.Text(
                                                "Normalization Method Explanation",
                                                size="sm",
                                            ))
                                    ]),
                                dbc.Input(id="median_filter_normal", type="number", min=0, max=100, value=50,style={
                                                                                                            'width': '20%',
                                                                                                            'borderWidth': '1px',
                                                                                                            'borderRadius': '5px',
                                                                                                            'textAlign': 'center'
                                                                                                        })
                            ], className='mt-2'),
                            dbc.InputGroup([
                                dbc.Label("Allowed Missing Value", html_for="allow_nas"),
                                dmc.HoverCard(
                                    children=[
                                        dmc.HoverCardTarget(DashIconify(icon="mdi:question-mark-circle",width=30, height=22, rotate=0,color='#3385ff')),
                                        dmc.HoverCardDropdown(dmc.Text(
                                                "Normalization Method Explanation",
                                                size="sm",
                                            ))
                                    ]),
                                dbc.Input(id="allow_nas_normal", type="number", min=0, max=4, value=1,style={'width': '20%',
                                                                                                            'borderWidth': '1px',
                                                                                                            'borderRadius': '5px',
                                                                                                            'textAlign': 'center',
                                                                                                            'marginLeft': '3%'
                                                                                                        })
                            ], className='mt-2'),
                            dbc.InputGroup([
                                dbc.Label("Normalization Method", html_for="normalization"),
                                dmc.HoverCard(
                                    children=[
                                        dmc.HoverCardTarget(DashIconify(icon="mdi:question-mark-circle",width=30, height=22, rotate=0,color='#3385ff')),
                                        dmc.HoverCardDropdown(dmc.Text(
                                                "Normalization Method Explanation",
                                                size="sm",
                                            ))
                                    ])
                            ], className='mt-2'),
                            dbc.RadioItems(
                                options=[
                                    {"label": "Ratio", "value": 1},
                                    {"label": "Median", "value": 2},
                                ],
                                value=1,
                                id="normalization-input_normal",
                                style={'marginBottom': '3%'},
                            ),
                            dmc.Button(
                            "Process Data",
                            id="loading-button_normal",
                            leftSection=DashIconify(icon="fluent:database-plug-connected-20-filled"),
                            loaderProps={"type": "dots"},
                            variant="gradient",
                            gradient={"from": "indigo", "to": "cyan"}
                        ),
                        dmc.Text(id="clicked-output_normal", mt=10),
                        ]),
                    ]), width=4),

                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Select Your Baits"),
                        dbc.CardBody([
                            html.Div(id='checkbox_ui_output_normal', className='mt-3')
                        ])
                    ]), width=4),
                ], className='mb-4')
            ]),
            dcc.Tab(value='tab2',label='Condition Comparison DIA-NN Data Process', children=[
                dbc.Row([
                    # Upload Data Card
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Upload Data"),
                        dbc.CardBody([
                        dcc.Upload(
                                    id='upload-data_cond',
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
                                html.Div(id='output-data-upload_cond'),
                        ])
                    ]), width=4),

                    # Select Parameters Card
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Select Your Parameters"),
                        dbc.CardBody([
                            dbc.InputGroup([
                                dbc.Label("Median Filter Cutoff (%)", html_for="median_filter"),
                                dmc.HoverCard(
                                    children=[
                                        dmc.HoverCardTarget(DashIconify(icon="mdi:question-mark-circle",width=30, height=22, rotate=0,color='#3385ff')),
                                        dmc.HoverCardDropdown(dmc.Text(
                                                "Normalization Method Explanation",
                                                size="sm",
                                            ))
                                    ]),
                                dbc.Input(id="median_filter", type="number", min=0, max=100, value=50,style={
                                                                                                            'width': '20%',
                                                                                                            'borderWidth': '1px',
                                                                                                            'borderRadius': '5px',
                                                                                                            'textAlign': 'center'
                                                                                                        })
                            ], className='mt-2'),
                            dbc.InputGroup([
                                dbc.Label("Allowed Missing Value", html_for="allow_nas"),
                                dmc.HoverCard(
                                    children=[
                                        dmc.HoverCardTarget(DashIconify(icon="mdi:question-mark-circle",width=30, height=22, rotate=0,color='#3385ff')),
                                        dmc.HoverCardDropdown(dmc.Text(
                                                "Normalization Method Explanation",
                                                size="sm",
                                            ))
                                    ]),
                                dbc.Input(id="allow_nas", type="number", min=0, max=4, value=1,style={'width': '20%',
                                                                                                        'borderWidth': '1px',
                                                                                                        'borderRadius': '5px',
                                                                                                        'textAlign': 'center'
                                                                                                        })
                            ], className='mt-2'),
                            dbc.InputGroup([
                                dbc.Label("Low Cutoff for Log2FC", html_for="low_log2fc"),
                                dmc.HoverCard(
                                    children=[
                                        dmc.HoverCardTarget(DashIconify(icon="mdi:question-mark-circle",width=30, height=22, rotate=0,color='#3385ff')),
                                        dmc.HoverCardDropdown(dmc.Text(
                                                "Normalization Method Explanation",
                                                size="sm",
                                            ))
                                    ]),
                                dbc.Input(id="low_log2fc", type="number", min=0, max=20, value=0.58,style={
                                                                                                            'width': '20%',
                                                                                                            'borderWidth': '1px',
                                                                                                            'borderRadius': '5px',
                                                                                                            'textAlign': 'center'
                                                                                                        })
                            ], className='mt-2'),
                            dbc.InputGroup([
                                dbc.Label("Low Cutoff for adjpval", html_for="low_adjp"),
                                dmc.HoverCard(
                                    children=[
                                        dmc.HoverCardTarget(DashIconify(icon="mdi:question-mark-circle",width=30, height=22, rotate=0,color='#3385ff')),
                                        dmc.HoverCardDropdown(dmc.Text(
                                                "Normalization Method Explanation",
                                                size="sm",
                                            ))
                                    ]),
                                dbc.Input(id="low_adjp", type="number", min=0, max=1, value=0.05,style={'width': '20%',
                                                                                                        'borderWidth': '1px',
                                                                                                        'borderRadius': '5px',
                                                                                                        'textAlign': 'center'
                                                                                                        })
                            ], className='mt-2'),
                            dbc.InputGroup([
                                dbc.Label("Normalization Method", html_for="normalization"),
                                dmc.HoverCard(
                                    children=[
                                        dmc.HoverCardTarget(DashIconify(icon="mdi:question-mark-circle",width=30, height=22, rotate=0,color='#3385ff')),
                                        dmc.HoverCardDropdown(dmc.Text(
                                                "Normalization Method Explanation",
                                                size="sm",
                                            ))
                                    ])
                            ], className='mt-2'),
                            dbc.RadioItems(
                                options=[
                                    {"label": "Ratio", "value": 1},
                                    {"label": "Median", "value": 2},
                                ],
                                value=1,
                                id="normalization-input_cond",
                                style={'marginBottom': '3%'},
                            ),
                            dmc.Button(
                            "Process Data",
                            id="loading-button_cond",
                            leftSection=DashIconify(icon="fluent:database-plug-connected-20-filled"),
                            loaderProps={"type": "dots"},
                            variant="gradient",
                            gradient={"from": "indigo", "to": "cyan"}
                        ),
                        dmc.Text(id="clicked-output_cond", mt=10),
                        ])
                    ]), width=4),

                    # Select Baits Card
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Select Your Bait For Normalization"),
                        dbc.CardBody([
                            dbc.InputGroup([
                                dbc.Label("Condition Comparison", html_for="cond_direction"),
                                dmc.HoverCard(
                                    children=[
                                        dmc.HoverCardTarget(DashIconify(icon="mdi:question-mark-circle",width=30, height=22, rotate=0,color='#3385ff')),
                                        dmc.HoverCardDropdown(dmc.Text(
                                                "Normalization Method Explanation",
                                                size="sm",
                                            ))
                                    ])
                            ], className='mt-2'),
                            dbc.RadioItems(
                                options=[
                                    {"label": "Cond1 vs. Cond2", "value": 1},
                                    {"label": "Cond2 vs. Cond1", "value": 2},
                                ],
                                value=1,
                                id="cond_direction-input_cond",
                                style={'marginBottom': '3%'},
                            ),
                            html.Div(id='checkbox_ui_output_cond', className='mt-3')
                        ])
                    ]), width=4),
                ], className='mb-4'),
            ]),
            dcc.Tab(value='tab3',label='Whole Proteomics DIA-NN Data Process', children=[
                dbc.Row([
                    # Upload Data Card
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Upload Data"),
                        dbc.CardBody([
                        dcc.Upload(
                                    id='upload-data_whole',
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
                                html.Div(id='output-data-upload_whole'),
                        ])
                    ]), width=4),

                    # Select Parameters Card
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Select Your Parameters"),
                        dbc.CardBody([
                            dbc.RadioItems(
                                id="condition",
                                options=[
                                    {"label": "Cond1 vs. Cond2", "value": 1},
                                    {"label": "Cond2 vs. Cond1", "value": 2}
                                ], value= 1),
                            dbc.InputGroup([
                                dbc.Label("Median Filter Cutoff (%)", html_for="median_filter"),
                                dmc.HoverCard(
                                    children=[
                                        dmc.HoverCardTarget(DashIconify(icon="mdi:question-mark-circle",width=30, height=22, rotate=0,color='#3385ff')),
                                        dmc.HoverCardDropdown(dmc.Text(
                                                "Normalization Method Explanation",
                                                size="sm",
                                            ))
                                    ]),
                                dbc.Input(id="median_filter", type="number", min=0, max=100, value=50,style={
                                                                                                            'width': '20%',
                                                                                                            'borderWidth': '1px',
                                                                                                            'borderRadius': '5px',
                                                                                                            'textAlign': 'center'
                                                                                                        })
                            ], className='mt-2'),
                            dbc.InputGroup([
                                dbc.Label("Allowed Missing Value", html_for="allow_nas"),
                                dmc.HoverCard(
                                    children=[
                                        dmc.HoverCardTarget(DashIconify(icon="mdi:question-mark-circle",width=30, height=22, rotate=0,color='#3385ff')),
                                        dmc.HoverCardDropdown(dmc.Text(
                                                "Normalization Method Explanation",
                                                size="sm",
                                            ))
                                    ]),
                                dbc.Input(id="allow_nas", type="number", min=0, max=4, value=1,style={
                                                                                                            'width': '20%',
                                                                                                            'borderWidth': '1px',
                                                                                                            'borderRadius': '5px',
                                                                                                            'textAlign': 'center'
                                                                                                        })
                            ], className='mt-2'),
                            dbc.InputGroup([
                                dbc.Label("Normalization Method", html_for="normalization"),
                                dmc.HoverCard(
                                    children=[
                                        dmc.HoverCardTarget(DashIconify(icon="mdi:question-mark-circle",width=30, height=22, rotate=0,color='#3385ff')),
                                        dmc.HoverCardDropdown(dmc.Text(
                                                "Normalization Method Explanation",
                                                size="sm",
                                            ))
                                    ])
                            ], className='mt-2'),
                            dbc.RadioItems(
                                options=[
                                    {"label": "Ratio", "value": 1},
                                    {"label": "Median", "value": 2},
                                ],
                                value=1,
                                id="normalization-input_whole",
                                style={'marginBottom': '3%'},
                            ),
                            dmc.Button(
                            "Process Data",
                            id="loading-button_whole",
                            leftSection=DashIconify(icon="fluent:database-plug-connected-20-filled"),
                            loaderProps={"type": "dots"},
                            variant="gradient",
                            gradient={"from": "indigo", "to": "cyan"}
                        ),
                        dmc.Text(id="clicked-output_whole", mt=10)
                        ])
                    ]), width=4),

                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Select Your Baits"),
                        dbc.CardBody([
                            html.Div(id='checkbox_ui_output_whole', className='mt-3')
                        ])
                    ]), width=4),
                ], className='mb-4')
            ])
        ],style={'marginBottom': '2%'}),
        dbc.Row([
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Please Select the Bait for Results"),
                        dbc.CardBody([
                            html.Div(id='result_baits_normal'),
                            dmc.Button("Apply", id='btn_normal',
                                       variant="gradient",
                                       gradient={"from": "orange", "to": "red"},)
                        ])
                    ])),
                ], className='mb-4'),
        dbc.Row([
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Volcano Plot"),
                        dbc.CardBody([
                            dmc.Button(
                            "Download Plot",
                            id="download_plot_normal",
                            leftSection=DashIconify(icon="tabler:chart-scatter"),
                            variant="gradient",
                            gradient={"from": "teal", "to": "lime", "deg": 105}
                        ),dcc.Download(id="download-plot_normal"),
                            dcc.Graph(id="processed_volcano_normal")
                        ])
                    ]), width=6),

                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Table"),
                        dbc.CardBody([
                            dmc.Button(
                            "Download Table",
                            id="download_table_normal",
                            leftSection=DashIconify(icon="tabler:table-down"),
                            style={'marginBottom': '2%'},
                            variant="gradient",
                            gradient={"from": "teal", "to": "lime", "deg": 105}
                        ),dcc.Download(id="download-table_normal"),
                            html.Div(id='result_table')
                        ])
                    ]), width=6),
                ]),
    ], className="mt-4"),
    )]

######### Normal IP DIA-NN Data Process Callbacks #########

### Upload Data Callback ###
@callback(
    Output(f'output-data-upload_normal', 'children'),
    Output(f'checkbox_ui_output_normal', 'children'),
    Input(f'upload-data_normal', 'contents'),
    State(f'upload-data_normal', 'filename'),
    prevent_initial_call=True
)
def update_output(contents, filenames):
    if contents:
        upload_out, checkbox_out = func.handle_upload(contents, filenames)
        return upload_out, checkbox_out
    return None, None

### Process Data Callback ###
@callback(
    Output('processed_volcano_normal', 'figure',allow_duplicate=True),
    Output('result_table', 'children'),
    Output('result_baits_normal', 'children'),
    Output("clicked-output_normal", "children"),
    Input('upload-data_normal', 'contents'),
    State('upload-data_normal', 'filename'),
    Input('loading-button_normal', 'n_clicks'),
    Input('median_filter_normal', 'value'),
    Input('allow_nas_normal', 'value'),
    Input('normalization-input_normal', 'value'),
    State('checkbox_ui_output_normal', 'children'),
    running=[(Output("loading-button_normal", "loading"), True, False)],
    prevent_initial_call=True,
)

def show_results_normal_IP(contents,filename,n_clicks, median_filter, allow_nas, normalization,baits):
    if n_clicks is None:
        raise PreventUpdate
    fig, table, baits, text = func.show_results_normal_IP(contents, filename,n_clicks, median_filter, allow_nas, normalization, baits)
    return fig, table, baits, text

### Show volcano plot Callback ###
@callback(
    Output('processed_volcano_normal', 'figure',allow_duplicate=True),
    Input('btn_normal', 'n_clicks'),
    State('result_baits_normal', 'children'),
    prevent_initial_call=True,
)

def update_plot(n_clicks, baits):
    bait = baits['props']['value']
    if n_clicks is None:
        raise PreventUpdate
    fig = func.processed_volcano(bait)
    return fig

### Download volcano plot Callback ###
@callback(
    Output('download-plot_normal', 'data'),
    Input('download_plot_normal', 'n_clicks'),
    State('result_baits_normal', 'children'),
    prevent_initial_call=True,
)

def download_plot(n_clicks,baits):
    bait = baits['props']['value']
    if n_clicks is None:
        raise PreventUpdate
    return dcc.send_file(os.path.join(os.path.dirname(os.path.dirname(__file__)), f"Results/{bait}.html"))

### Download table Callback ###
@callback(
    Output('download-table_normal', 'data'),
    Input('download_table_normal', 'n_clicks'),
    prevent_initial_call=True,
)

def download_table_normal(n_clicks):
    if n_clicks is None:
        raise PreventUpdate
    return dcc.send_file(os.path.join(os.path.dirname(os.path.dirname(__file__)), f"Results/Results.csv"))