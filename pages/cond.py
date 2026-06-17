# Import packages
import dash
from dash import html, dcc, callback, Output, Input, State, dash_table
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
                        dbc.DropdownMenuItem("Condition Comparison DIA-NN Data Process", href="cond", active=True),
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
    html.Div(dbc.Container([
        dcc.Tabs(id='Tabs',value='tab1',children=[
            dcc.Tab(value='tab1',label='Condition Comparison DIA-NN Data Process', children=[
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
                                        "OR Report.parquet\n"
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
                                dbc.Input(id="median_filter_cond", type="number", min=0, max=100, value=50,style={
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
                                dbc.Input(id="allow_nas_cond", type="number", min=0, max=4, value=1,style={'width': '20%',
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
                                dbc.Input(id="low_adjp", type="number", min=0, max=1, value=0.1,style={'width': '20%',
                                                                                                        'borderWidth': '1px',
                                                                                                        'borderRadius': '5px',
                                                                                                        'textAlign': 'center'
                                                                                                        })
                            ], className='mt-2'),dbc.InputGroup([
                                dbc.Label("PSMs Cutoff", html_for="psms_cutoff_cond"),
                                dmc.HoverCard(
                                    children=[
                                        dmc.HoverCardTarget(DashIconify(icon="mdi:question-mark-circle",width=30, height=22, rotate=0,color='#3385ff')),
                                        dmc.HoverCardDropdown(dmc.Text(
                                                "PSMs Cutoff Explanation",
                                                size="sm",
                                            ))
                                    ]),
                                dbc.Input(id="psms_cutoff_cond", type="number", min=0, value=8,style={'width': '20%',
                                                                                                            'borderWidth': '1px',
                                                                                                            'borderRadius': '5px',
                                                                                                            'textAlign': 'center',
                                                                                                            'marginLeft': '3%'
                                                                                                        })
                            ], className='mt-2'),
                            dbc.InputGroup([
                                dbc.Label("Bait Gene Name", html_for="bait_name_cond"),
                                dmc.HoverCard(
                                    children=[
                                        dmc.HoverCardTarget(DashIconify(icon="mdi:question-mark-circle",width=30, height=22, rotate=0,color='#3385ff')),
                                        dmc.HoverCardDropdown(dmc.Text(
                                                "Bait Name Explanation",
                                                size="sm",
                                            ))
                                    ]),
                                dbc.Input(id="bait_name_cond", type="text",style={'width': '20%',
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
                        dbc.CardHeader("Select Your Bait and Condition Comparison"),
                        dbc.CardBody([
                            html.Div(id='checkbox_ui_output_cond', className='mt-3'),
                        dbc.CardBody([
                            html.Div(id='condition_confimation'),
                            dmc.Button("Confirm", id='btn_cond_conf',
                                       variant="gradient",
                                       gradient={"from": "indigo", "to": "cyan"},)
                        ]),
                            html.Div(id='conditions_output', className='mt-3')
                        ])
                    ]), width=4),
                ], className='mb-4'),
            ]),
        ],style={'marginBottom': '2%'}),
        dbc.Row([
                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Please Select the Bait for Results"),
                        dbc.CardBody([
                            html.Div(id='result_baits_cond'),
                            dmc.Button("Apply", id='btn_cond',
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
                            id="download_plot_cond",
                            leftSection=DashIconify(icon="tabler:chart-scatter"),
                            variant="gradient",
                            gradient={"from": "teal", "to": "lime", "deg": 105}
                        ),dcc.Download(id="download-plot_cond"),
                            dcc.Graph(id="processed_volcano_cond")
                        ])
                    ]), width=6),

                    dbc.Col(dbc.Card([
                        dbc.CardHeader("Table"),
                        dbc.CardBody([
                            dmc.Button(
                            "Download Table",
                            id="download_table_cond",
                            leftSection=DashIconify(icon="tabler:table-down"),
                            style={'marginBottom': '2%'},
                            variant="gradient",
                            gradient={"from": "teal", "to": "lime", "deg": 105}
                        ),dcc.Download(id="download-table_cond"),
                            html.Div(id='result_table_cond')
                        ])
                    ]), width=6),
                ]),
    ], className="mt-4"),
    )]

######### Normal IP DIA-NN Data Process Callbacks #########

### Upload Data Callback ###
@callback(
    Output(f'output-data-upload_cond', 'children'),
    Output(f'checkbox_ui_output_cond', 'children'),
    Input(f'upload-data_cond', 'contents'),
    State(f'upload-data_cond', 'filename'),
    prevent_initial_call=True
)
def update_output(contents, filenames):
    func.cleanup_tmp()
    if contents:
        upload_out, checkbox_out = func.handle_upload_cond(contents, filenames)
        return upload_out, checkbox_out
    return None, None

@callback(
    Output('conditions_output', 'children',allow_duplicate=True),
    Input('btn_cond_conf', 'n_clicks'),
    State('checkbox_ui_output_cond', 'children'),
    prevent_initial_call=True
)

def comdition_selection(n_clicks, baits):
    baits_labels = baits[0]['props']['value']
    if n_clicks is None:
        raise PreventUpdate
    if baits_labels:
        checkbox_out = func.conditions_making(baits_labels)
        return checkbox_out
    return None

### Process Data Callback ###
@callback(
    Output('processed_volcano_cond', 'figure',allow_duplicate=True),
    Output('result_table_cond', 'children',allow_duplicate=True),
    Output('result_baits_cond', 'children'),
    Output("clicked-output_cond", "children"),
    Input('upload-data_cond', 'contents'),
    State('upload-data_cond', 'filename'),
    Input('loading-button_cond', 'n_clicks'),
    Input('median_filter_cond', 'value'),
    Input('allow_nas_cond', 'value'),
    Input('low_log2fc', 'value'),
    Input('low_adjp', 'value'),
    Input('psms_cutoff_cond', 'value'),
    Input('bait_name_cond', 'value'),
    Input('normalization-input_cond', 'value'),
    State('checkbox_ui_output_cond', 'children'),
    State('conditions_output', 'children'),
    running=[(Output("loading-button_cond", "loading"), True, False)],
    prevent_initial_call=True,
)

def show_results_cond_comp(contents,filename,n_clicks, median_filter, allow_nas,low_log2FC,low_adjpval,psm_cutoff, bait_name,normalization,baits,comparison_direction):
    if n_clicks is None:
        raise PreventUpdate
    fig, table, baits, text = func.show_results_cond_comp(contents, filename,n_clicks, median_filter, allow_nas,low_log2FC,low_adjpval,psm_cutoff,bait_name ,normalization, baits,comparison_direction)
    return fig, table, baits, text

### Show volcano plot Callback ###
@callback(
    Output('processed_volcano_cond', 'figure',allow_duplicate=True),
    Output('result_table_cond', 'children',allow_duplicate=True),
    Input('btn_cond', 'n_clicks'),
    Input('bait_name_cond', 'value'),
    State('result_baits_cond', 'children'),
    State('checkbox_ui_output_cond', 'children'),
    State('conditions_output', 'children'),
    prevent_initial_call=True,
)

def update_plot(n_clicks,bait_name, conditions, baits, comparison_direction):
    if n_clicks is None:
        raise PreventUpdate
    baits_value = baits[0]['props']['value']
    comparison_index = comparison_direction['props']['children'][1]['props']['value']
    if comparison_index == 1:
        comparison = f'{baits_value[0]}_vs_{baits_value[1]}'
    else:
        comparison = f'{baits_value[1]}_vs_{baits_value[0]}'
    fig = func.processed_volcano_cond(bait_name,comparison,conditions['props']['value'])
    if conditions['props']['value'] == 'Filtered Data':
        data = pd.read_csv(os.path.join(os.path.dirname(os.path.dirname(__file__)), f"Results/{comparison}_filtered_results.csv")) 
    else:
        data = pd.read_csv(os.path.join(os.path.dirname(os.path.dirname(__file__)), f"Results/{comparison}_results.csv"))
    table = dash_table.DataTable(
        id='result_table',
        columns=[{"name": i, "id": i} for i in data.columns],
        data=data.to_dict('records'),
        page_size=10,
        style_table={'overflowX': 'auto'},
        filter_action="native",
        sort_action="native",
        sort_mode="multi"
    )
    return fig, table

### Download volcano plot Callback ###
@callback(
    Output('download-plot_cond', 'data'),
    Input('download_plot_cond', 'n_clicks'),
    State('result_baits_cond', 'children'),
    State('checkbox_ui_output_cond', 'children'),
    State('conditions_output', 'children'),
    prevent_initial_call=True,
)

def download_plot(n_clicks,conditions, baits, comparison_direction):
    if n_clicks is None:
        raise PreventUpdate
    baits_value = baits[0]['props']['value']
    comparison_index = comparison_direction['props']['children'][1]['props']['value']
    if comparison_index == 1:
        comparison = f'{baits_value[0]}_vs_{baits_value[1]}'
    else:
        comparison = f'{baits_value[1]}_vs_{baits_value[0]}'
    if conditions['props']['value'] == 'Filtered Data':
        return dcc.send_file(os.path.join(os.path.dirname(os.path.dirname(__file__)), f"Results/{comparison}_filtered.html"))
    else:
        return dcc.send_file(os.path.join(os.path.dirname(os.path.dirname(__file__)), f"Results/{comparison}_full.html"))

### Download table Callback ###
@callback(
    Output('download-table_cond', 'data'),
    Input('download_table_cond', 'n_clicks'),
    State('result_baits_cond', 'children'),
    State('checkbox_ui_output_cond', 'children'),
    State('conditions_output', 'children'),
    prevent_initial_call=True,
)

def download_table(n_clicks,conditions, baits, comparison_direction):
    if n_clicks is None:
        raise PreventUpdate
    baits_value = baits[0]['props']['value']
    comparison_index = comparison_direction['props']['children'][1]['props']['value']
    if comparison_index == 1:
        comparison = f'{baits_value[0]}_vs_{baits_value[1]}'
    else:
        comparison = f'{baits_value[1]}_vs_{baits_value[0]}'
    if conditions['props']['value'] == 'Filtered Data':
        return dcc.send_file(os.path.join(os.path.dirname(os.path.dirname(__file__)), f"Results/{comparison}_filtered_results.csv"))
    else:
        return dcc.send_file(os.path.join(os.path.dirname(os.path.dirname(__file__)), f"Results/{comparison}_results.csv"))