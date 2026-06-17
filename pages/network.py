import base64
import copy
import io
import re

import dash
from dash import Input, Output, State, callback, dcc, html
from dash.exceptions import PreventUpdate
import dash_bootstrap_components as dbc
import dash_mantine_components as dmc
import dash_cytoscape as cyto
from dash_iconify import DashIconify
import pandas as pd


dash.register_page(__name__, path='/network')


def _group_id_from_name(group_name):
    normalized = re.sub(r'[^a-zA-Z0-9_]+', '_', str(group_name).strip().lower())
    normalized = normalized.strip('_') or 'custom_group'
    return f'group_{normalized}'


def _parse_functional_results(contents, filename):
    if not contents:
        return pd.DataFrame(columns=['source', 'term_name', 'overlap_proteins', 'p_value'])

    _, content_string = contents.split(',', 1)
    decoded = base64.b64decode(content_string)

    text = None
    for encoding in ['utf-8', 'latin-1']:
        try:
            text = decoded.decode(encoding)
            break
        except UnicodeDecodeError:
            continue

    if text is None:
        return pd.DataFrame(columns=['source', 'term_name', 'overlap_proteins', 'p_value'])

    lower_name = (filename or '').lower()
    sep = '\t' if lower_name.endswith('.tsv') else None
    table = pd.read_csv(io.StringIO(text), sep=sep, engine='python')

    normalized_columns = {
        str(column).strip().lower().replace(' ', '_'): column
        for column in table.columns
    }

    required = {'source', 'overlap_proteins'}
    if not required.issubset(set(normalized_columns.keys())):
        return pd.DataFrame(columns=['source', 'term_name', 'overlap_proteins', 'p_value'])

    term_column = normalized_columns.get('term_name') or normalized_columns.get('name')
    pvalue_column = normalized_columns.get('p-value') or normalized_columns.get('p_value')

    result = pd.DataFrame(
        {
            'source': table[normalized_columns['source']].astype(str).str.strip(),
            'overlap_proteins': table[normalized_columns['overlap_proteins']].astype(str).str.strip(),
            'term_name': table[term_column].astype(str).str.strip() if term_column else 'Unknown Term',
            'p_value': pd.to_numeric(table[pvalue_column], errors='coerce') if pvalue_column else 1.0,
        }
    )

    result = result[(result['source'] != '') & (result['overlap_proteins'] != '')]
    result = result[result['overlap_proteins'].str.upper() != 'N/A']
    result = result.sort_values('p_value', ascending=True, na_position='last')
    return result


def _split_overlap_genes(overlap_text):
    values = [item.strip() for item in str(overlap_text).split(',')]
    return [item for item in values if item]


def _build_layout_config(layout_name):
    name = (layout_name or 'cose').strip().lower()
    config = {
        'name': name,
        'fit': True,
        'padding': 30,
        'animate': False,
    }
    if name == 'cose':
        # Randomize start positions so first layout pass does not collapse nodes.
        config['randomize'] = True
    return config


def _source_label(source_code):
    source_text = str(source_code or '').strip()
    source_map = {
        'GO:BP': 'Gene Ontology: Biological Process',
        'GO:MF': 'Gene Ontology: Molecular Function',
        'GO:CC': 'Gene Ontology: Cellular Component',
        'REAC': 'Reactome Pathways',
        'KEGG': 'KEGG Pathways',
        'WP': 'WikiPathways',
        'CORUM': 'CORUM Protein Complexes',
        'HP': 'Human Phenotype Ontology',
        'HPA': 'Human Protein Atlas',
        'MIRNA': 'miRNA Targets',
        'TF': 'Transcription Factor Targets',
    }
    full_name = source_map.get(source_text)
    if not full_name:
        return source_text
    return f'{full_name} ({source_text})'


def _parse_uploaded_edges(contents, filename):
    if not contents:
        return pd.DataFrame(columns=['source', 'target', 'weight', 'evidence'])

    _, content_string = contents.split(',', 1)
    decoded = base64.b64decode(content_string)

    text = None
    for encoding in ['utf-8', 'latin-1']:
        try:
            text = decoded.decode(encoding)
            break
        except UnicodeDecodeError:
            continue

    if text is None:
        return pd.DataFrame(columns=['source', 'target', 'weight', 'evidence'])

    lower_name = (filename or '').lower()
    if lower_name.endswith('.csv') or lower_name.endswith('.tsv') or lower_name.endswith('.txt'):
        sep = '\t' if lower_name.endswith('.tsv') else None
        table = pd.read_csv(io.StringIO(text), sep=sep, engine='python')

        normalized_columns = {
            str(column).strip().lower().replace(' ', '_'): column
            for column in table.columns
        }

        if 'genes' not in normalized_columns or 'bait' not in normalized_columns:
            return pd.DataFrame(columns=['source', 'target', 'weight', 'evidence'])

        edges = pd.DataFrame(
            {
                'source': table[normalized_columns['bait']].astype(str).str.strip(),
                'target': table[normalized_columns['genes']].astype(str).str.strip(),
            }
        )
        edges = edges[(edges['source'] != '') & (edges['target'] != '')]
        edges = edges[edges['source'] != edges['target']]
        edges = edges.drop_duplicates(['source', 'target'])

        if edges.empty:
            return pd.DataFrame(columns=['source', 'target', 'weight', 'evidence'])

        edges['weight'] = 1.0
        edges['evidence'] = 'uploaded_bait_genes'
        return edges

    return pd.DataFrame(columns=['source', 'target', 'weight', 'evidence'])


layout = [
    dcc.Store(id='protein-network-store'),
    dcc.Store(id='protein-network-original-elements'),
    dcc.Store(id='protein-network-history', data=[]),
    dcc.Store(id='protein-network-functional-store', data=[]),
    html.Nav(className='navbar navbar-expand-md navbar-default', children=[
        html.Div(className='container-fluid', children=[
            html.A(className='navbar-brand', href='/', children=[
                html.Img(className='custom-image', src='/assets/PRIME_logo.png', height='50px')]),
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
                        html.A(className='nav-link active', href='network', children=[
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
    ]),
    dbc.Container([
        dbc.Row([
            dbc.Col(dbc.Card([
                dbc.CardHeader('Upload Protein Network Data'),
                dbc.CardBody([
                    dcc.Upload(
                        id='protein-network-upload',
                        children=html.Div([
                            "Upload a table file (.csv/.tsv/.txt) with at least two columns: 'Genes' and 'Bait'",
                            html.Br(),
                            html.A('Select File')
                        ]),
                        style={
                            'width': '100%',
                            'height': '110px',
                            'lineHeight': '34px',
                            'borderWidth': '1px',
                            'borderStyle': 'dashed',
                            'borderRadius': '5px',
                            'textAlign': 'center',
                            'paddingTop': '20px'
                        },
                        multiple=False
                    ),
                    html.Div(id='protein-network-upload-status', style={'marginTop': '10px', 'fontSize': '13px', 'color': '#555'}),
                    html.Br(),
                    dbc.Label('Graph Layout'),
                    dcc.Dropdown(
                        id='protein-network-layout',
                        options=[
                            {'label': 'Cose', 'value': 'cose'},
                            {'label': 'Circle', 'value': 'circle'},
                            {'label': 'Grid', 'value': 'grid'},
                            {'label': 'Concentric', 'value': 'concentric'}
                        ],
                        value='cose',
                        clearable=False
                    ),
                    html.Br(),
                    dmc.Button(
                        'Generate Network',
                        id='protein-network-run',
                        leftSection=DashIconify(icon='fluent:database-plug-connected-20-filled'),
                        loaderProps={'type': 'dots'},
                        variant='gradient',
                        gradient={'from': 'indigo', 'to': 'cyan'},
                        style={'width': '100%'}
                    ),
                    html.Hr(),
                    dbc.Label('Group Selected Nodes'),
                    dbc.Input(
                        id='protein-network-group-name',
                        type='text',
                        placeholder='Example: Group A'
                    ),
                    html.Br(),
                    dbc.Label('Group Color'),
                    dbc.Input(
                        id='protein-network-group-color',
                        type='color',
                        value='#2e7d32'
                    ),
                    html.Br(),
                    dbc.Row([
                        dbc.Col(
                            dbc.Button(
                                'Apply Group/Color',
                                id='protein-network-apply-group',
                                className='w-100',
                                style={'backgroundColor': '#2e8b57', 'borderColor': '#2e8b57', 'color': '#ffffff'}
                            ),
                            width=8
                        ),
                        dbc.Col(
                            dbc.Button(
                                'Undo',
                                id='protein-network-undo',
                                className='w-100',
                                style={'backgroundColor': '#b08b2f', 'borderColor': '#b08b2f', 'color': '#ffffff'}
                            ),
                            width=4
                        ),
                    ], className='g-2'),
                    html.Div(id='protein-network-group-status', style={'marginTop': '10px', 'fontSize': '13px', 'color': '#555'}),
                    html.Hr(),
                    dbc.Label('Upload Functional Profiling Results'),
                    dcc.Upload(
                        id='protein-network-functional-upload',
                        children=html.Div([
                            'Upload functional profiling results (.csv/.tsv)',
                            html.Br(),
                            html.A('Select File')
                        ]),
                        style={
                            'width': '100%',
                            'height': '90px',
                            'lineHeight': '30px',
                            'borderWidth': '1px',
                            'borderStyle': 'dashed',
                            'borderRadius': '5px',
                            'textAlign': 'center',
                            'paddingTop': '14px'
                        },
                        multiple=False
                    ),
                    html.Div(id='protein-network-functional-status', style={'marginTop': '10px', 'fontSize': '13px', 'color': '#555'}),
                    html.Br(),
                    dbc.Label('Source From Functional Results'),
                    dcc.Dropdown(
                        id='protein-network-functional-source',
                        options=[],
                        value=None,
                        placeholder='Upload results and choose a source',
                        clearable=False
                    ),
                    html.Br(),
                    dmc.Button(
                        'Apply Source Grouping',
                        id='protein-network-apply-source-group',
                        leftSection=DashIconify(icon='fluent:database-plug-connected-20-filled'),
                        loaderProps={'type': 'dots'},
                        variant='gradient',
                        gradient={'from': 'indigo', 'to': 'cyan'},
                        style={'width': '100%'}
                    ),
                ])
            ]), width=4),
            dbc.Col(dbc.Card([
                dbc.CardHeader('Protein Interactome Mapping'),
                dbc.CardBody([
                    dbc.Row([
                        dbc.Col(
                            dmc.Button(
                                'Download Network',
                                id='protein-network-download',
                                leftSection=DashIconify(icon='mdi:graph-outline'),
                                variant='gradient',
                                gradient={'from': 'teal', 'to': 'lime', 'deg': 105},
                                style={'width': '100%'}
                            ),
                            width=4
                        )
                    ], className='g-2 mb-2'),
                    html.Div(
                        id='protein-network-status',
                        children='Upload or paste proteins and click Generate Network.',
                        style={'fontSize': '14px', 'fontWeight': '500', 'marginBottom': '10px'}
                    ),
                    cyto.Cytoscape(
                        id='protein-network-graph',
                        elements=[],
                        style={'width': '100%', 'height': '620px', 'border': '1px solid #e3e3e3'},
                        layout={'name': 'cose'},
                        autoRefreshLayout=False,
                        stylesheet=[
                            {
                                'selector': 'node',
                                'style': {
                                    'label': 'data(label)',
                                    'font-size': 11,
                                    'text-wrap': 'wrap',
                                    'text-max-width': 90,
                                    'background-color': 'data(color)',
                                    'color': '#1f1f1f',
                                    'text-outline-color': '#f2f2f2',
                                    'text-outline-width': 1,
                                    'width': 'mapData(degree, 1, 20, 26, 56)',
                                    'height': 'mapData(degree, 1, 20, 26, 56)'
                                }
                            },
                            {
                                'selector': 'node[node_type = "bait"]',
                                'style': {
                                    'shape': 'diamond'
                                }
                            },
                            {
                                'selector': 'node[node_type = "group_parent"]',
                                'style': {
                                    'shape': 'round-rectangle',
                                    'label': 'data(label)',
                                    'background-color': 'data(color)',
                                    'background-opacity': 0.18,
                                    'border-color': 'data(color)',
                                    'border-width': 2,
                                    'border-opacity': 0.75,
                                    'text-valign': 'top',
                                    'text-halign': 'center',
                                    'font-size': 12,
                                    'font-weight': 'bold',
                                    'padding': '22px',
                                    'color': '#1f1f1f'
                                }
                            },
                            {
                                'selector': 'edge',
                                'style': {
                                    'curve-style': 'bezier',
                                    'line-color': '#7f8c8d',
                                    'width': 'mapData(weight, 0, 1, 1, 6)',
                                    'opacity': 0.75,
                                    'font-size': 8
                                }
                            },
                            {
                                'selector': ':selected',
                                'style': {
                                    'background-color': '#ef6c00',
                                    'line-color': '#ef6c00',
                                    'target-arrow-color': '#ef6c00'
                                }
                            }
                        ]
                    )
                ])
            ]), width=8)
        ], className='g-3 mt-3 mb-4')
    ], fluid=True)
]


@callback(
    Output('protein-network-upload-status', 'children'),
    Input('protein-network-upload', 'contents'),
    State('protein-network-upload', 'filename'),
    prevent_initial_call=True
)
def update_upload_status(upload_contents, upload_filename):
    if not upload_contents:
        raise PreventUpdate

    edges = _parse_uploaded_edges(upload_contents, upload_filename)
    if edges.empty:
        return "Could not parse valid 'Genes' and 'Bait' pairs from uploaded file."

    return f"Parsed {len(edges)} interactions from {upload_filename}."


@callback(
    Output('protein-network-functional-store', 'data'),
    Output('protein-network-functional-source', 'options'),
    Output('protein-network-functional-source', 'value'),
    Output('protein-network-functional-status', 'children'),
    Input('protein-network-functional-upload', 'contents'),
    State('protein-network-functional-upload', 'filename'),
    prevent_initial_call=True
)
def update_functional_upload(functional_contents, functional_filename):
    if not functional_contents:
        raise PreventUpdate

    functional_df = _parse_functional_results(functional_contents, functional_filename)
    if functional_df.empty:
        return [], [], None, "Could not parse functional results. Ensure columns include 'Source' and 'Overlap Proteins'."

    unique_sources = sorted(functional_df['source'].dropna().astype(str).unique().tolist())
    options = [{'label': _source_label(source), 'value': source} for source in unique_sources]
    default_source = unique_sources[0] if unique_sources else None
    status = f"Parsed {len(functional_df)} functional rows from {functional_filename}."
    return functional_df.to_dict('records'), options, default_source, status


@callback(
    Output('protein-network-graph', 'elements'),
    Output('protein-network-graph', 'layout'),
    Output('protein-network-status', 'children'),
    Output('protein-network-store', 'data'),
    Output('protein-network-original-elements', 'data'),
    Output('protein-network-history', 'data'),
    Input('protein-network-run', 'n_clicks'),
    State('protein-network-upload', 'contents'),
    State('protein-network-upload', 'filename'),
    State('protein-network-layout', 'value'),
    prevent_initial_call=True
)
def generate_network(n_clicks, upload_contents, upload_filename, layout_name):
    if not n_clicks:
        raise PreventUpdate

    edges = _parse_uploaded_edges(upload_contents, upload_filename)
    layout_config = _build_layout_config(layout_name)
    if edges.empty:
        message = "Please upload a file with valid 'Genes' and 'Bait' columns and at least one interaction."
        return [], layout_config, message, {}, [], []

    degree = {}
    bait_nodes = set(edges['source'].astype(str).tolist())
    for _, row in edges.iterrows():
        src = str(row['source'])
        tgt = str(row['target'])
        degree[src] = degree.get(src, 0) + 1
        degree[tgt] = degree.get(tgt, 0) + 1

    node_ids = set(edges['source'].astype(str).tolist())
    node_ids.update(edges['target'].astype(str).tolist())

    elements = []
    for protein in sorted(node_ids):
        elements.append(
            {
                'data': {
                    'id': protein,
                    'label': protein,
                    'degree': max(degree.get(protein, 1), 1),
                    'node_type': 'bait' if protein in bait_nodes else 'gene',
                    'color': '#f57c00' if protein in bait_nodes else '#1976d2',
                    'group': 'Ungrouped'
                }
            }
        )

    for _, row in edges.iterrows():
        weight = float(row['weight']) if pd.notna(row['weight']) else 0.0
        elements.append(
            {
                'data': {
                    'source': str(row['source']),
                    'target': str(row['target']),
                    'weight': max(min(weight, 1.0), 0.0),
                    'evidence': str(row.get('evidence', 'n/a'))
                }
            }
        )

    status = (
        f'Network generated with {len(node_ids)} nodes and {len(edges)} edges '
        "from uploaded Bait -> Genes pairs."
    )

    store_data = {
        'nodes': len(node_ids),
        'edges': len(edges),
        'source': 'uploaded_bait_genes'
    }

    return elements, layout_config, status, store_data, copy.deepcopy(elements), []


@callback(
    Output('protein-network-graph', 'elements', allow_duplicate=True),
    Output('protein-network-group-status', 'children'),
    Output('protein-network-history', 'data', allow_duplicate=True),
    Input('protein-network-apply-group', 'n_clicks'),
    State('protein-network-graph', 'selectedNodeData'),
    State('protein-network-graph', 'elements'),
    State('protein-network-group-name', 'value'),
    State('protein-network-group-color', 'value'),
    State('protein-network-history', 'data'),
    prevent_initial_call=True
)
def apply_group_and_color(n_clicks, selected_nodes, elements, group_name, group_color, history):
    if not n_clicks:
        raise PreventUpdate

    if not elements:
        return dash.no_update, 'Generate a network first.', dash.no_update

    if not selected_nodes:
        return dash.no_update, 'Select one or more nodes on the graph first.', dash.no_update

    chosen_group = (group_name or '').strip() or 'Custom Group'
    chosen_color = (group_color or '').strip() or '#2e7d32'
    group_id = _group_id_from_name(chosen_group)
    selected_ids = {str(node.get('id')) for node in selected_nodes if node.get('id') is not None}

    updated_elements = []
    updated_count = 0
    node_parent_count = {}
    has_group_parent = False

    # First pass: update selected child nodes and detect existing group parent nodes.
    for element in elements:
        data = element.get('data', {})
        node_id = str(data.get('id')) if data.get('id') is not None else None

        if data.get('node_type') == 'group_parent':
            if node_id == group_id:
                new_data = dict(data)
                new_data['label'] = chosen_group
                new_data['color'] = chosen_color
                new_element = dict(element)
                new_element['data'] = new_data
                updated_elements.append(new_element)
                has_group_parent = True
            else:
                updated_elements.append(element)
            continue

        if node_id and node_id in selected_ids and 'source' not in data and 'target' not in data:
            new_data = dict(data)
            new_data['group'] = chosen_group
            new_data['color'] = chosen_color
            new_data['parent'] = group_id
            new_element = dict(element)
            new_element['data'] = new_data
            updated_elements.append(new_element)
            updated_count += 1
        else:
            updated_elements.append(element)

    # Ensure target group parent exists.
    if not has_group_parent:
        updated_elements.append(
            {
                'data': {
                    'id': group_id,
                    'label': chosen_group,
                    'color': chosen_color,
                    'node_type': 'group_parent'
                }
            }
        )

    # Count child nodes by parent and remove empty parent containers.
    for element in updated_elements:
        data = element.get('data', {})
        if data.get('node_type') == 'group_parent':
            continue
        if 'source' in data or 'target' in data:
            continue
        parent_id = data.get('parent')
        if parent_id:
            node_parent_count[parent_id] = node_parent_count.get(parent_id, 0) + 1

    cleaned_elements = []
    for element in updated_elements:
        data = element.get('data', {})
        if data.get('node_type') == 'group_parent' and node_parent_count.get(data.get('id'), 0) == 0:
            continue
        cleaned_elements.append(element)

    new_history = list(history or [])
    new_history.append(copy.deepcopy(elements))
    if len(new_history) > 20:
        new_history = new_history[-20:]

    return cleaned_elements, f'Applied group "{chosen_group}" and color {chosen_color} to {updated_count} nodes.', new_history


@callback(
    Output('protein-network-graph', 'elements', allow_duplicate=True),
    Output('protein-network-history', 'data', allow_duplicate=True),
    Output('protein-network-group-status', 'children', allow_duplicate=True),
    Input('protein-network-apply-source-group', 'n_clicks'),
    State('protein-network-functional-store', 'data'),
    State('protein-network-functional-source', 'value'),
    State('protein-network-graph', 'elements'),
    State('protein-network-history', 'data'),
    prevent_initial_call=True
)
def apply_source_grouping(n_clicks, functional_rows, selected_source, elements, history):
    if not n_clicks:
        raise PreventUpdate

    if not elements:
        return dash.no_update, dash.no_update, 'Generate a network first.'

    functional_df = pd.DataFrame(functional_rows or [])
    if functional_df.empty or not selected_source:
        return dash.no_update, dash.no_update, 'Upload functional profiling results and choose a source first.'

    source_df = functional_df[functional_df['source'] == selected_source]
    if source_df.empty:
        return dash.no_update, dash.no_update, f'No terms found for source {selected_source}.'

    term_colors = [
        '#00796b', '#1e88e5', '#8e24aa', '#ef6c00', '#c62828',
        '#6d4c41', '#2e7d32', '#1565c0', '#ad1457', '#00838f'
    ]

    node_ids_in_graph = {
        str(element.get('data', {}).get('id'))
        for element in elements
        if 'id' in element.get('data', {}) and element.get('data', {}).get('node_type') != 'group_parent'
    }

    node_assignment = {}
    term_palette = {}
    for term_index, row in enumerate(source_df.to_dict('records')):
        term_name = str(row.get('term_name', 'Unknown Term')).strip() or 'Unknown Term'
        term_id = _group_id_from_name(f"{selected_source}_{term_name}")
        term_palette[term_id] = term_colors[term_index % len(term_colors)]

        for gene in _split_overlap_genes(row.get('overlap_proteins', '')):
            if gene in node_ids_in_graph and gene not in node_assignment:
                node_assignment[gene] = {
                    'term_name': term_name,
                    'group_id': term_id,
                }

    if not node_assignment:
        return dash.no_update, dash.no_update, f'No overlap proteins from {selected_source} matched current network nodes.'

    updated_elements = []
    for element in elements:
        data = element.get('data', {})
        node_id = str(data.get('id')) if data.get('id') is not None else None

        if data.get('node_type') == 'group_parent':
            updated_elements.append(element)
            continue

        if node_id and node_id in node_assignment and 'source' not in data and 'target' not in data:
            assignment = node_assignment[node_id]
            assigned_color = term_palette.get(assignment['group_id'], '#1e88e5')

            new_data = dict(data)
            new_data['group'] = assignment['term_name']
            new_data['color'] = assigned_color
            new_data['parent'] = assignment['group_id']
            new_element = dict(element)
            new_element['data'] = new_data
            updated_elements.append(new_element)
        else:
            updated_elements.append(element)

    existing_parent_ids = {
        str(element.get('data', {}).get('id'))
        for element in updated_elements
        if element.get('data', {}).get('node_type') == 'group_parent'
    }

    for assignment in node_assignment.values():
        group_id = assignment['group_id']
        if group_id in existing_parent_ids:
            continue
        updated_elements.append(
            {
                'data': {
                    'id': group_id,
                    'label': f"{selected_source}: {assignment['term_name']}",
                    'color': term_palette.get(group_id, '#1e88e5'),
                    'node_type': 'group_parent'
                }
            }
        )
        existing_parent_ids.add(group_id)

    node_parent_count = {}
    for element in updated_elements:
        data = element.get('data', {})
        if data.get('node_type') == 'group_parent':
            continue
        if 'source' in data or 'target' in data:
            continue
        parent_id = data.get('parent')
        if parent_id:
            node_parent_count[parent_id] = node_parent_count.get(parent_id, 0) + 1

    cleaned_elements = []
    for element in updated_elements:
        data = element.get('data', {})
        if data.get('node_type') == 'group_parent' and node_parent_count.get(data.get('id'), 0) == 0:
            continue
        cleaned_elements.append(element)

    new_history = list(history or [])
    new_history.append(copy.deepcopy(elements))
    if len(new_history) > 20:
        new_history = new_history[-20:]

    return cleaned_elements, new_history, f'Applied source grouping from {selected_source} to {len(node_assignment)} nodes.'


@callback(
    Output('protein-network-graph', 'elements', allow_duplicate=True),
    Output('protein-network-history', 'data', allow_duplicate=True),
    Output('protein-network-group-status', 'children', allow_duplicate=True),
    Input('protein-network-undo', 'n_clicks'),
    State('protein-network-history', 'data'),
    prevent_initial_call=True
)
def undo_last_change(n_clicks, history):
    if not n_clicks:
        raise PreventUpdate

    if not history:
        return dash.no_update, dash.no_update, 'Nothing to undo.'

    previous_elements = history[-1]
    new_history = history[:-1]
    return previous_elements, new_history, 'Undid the last network edit.'

@callback(
    Output('protein-network-graph', 'generateImage'),
    Input('protein-network-download', 'n_clicks'),
    State('protein-network-graph', 'elements'),
    prevent_initial_call=True
)
def download_network_image(n_clicks, elements):
    if not n_clicks:
        raise PreventUpdate

    if not elements:
        raise PreventUpdate

    return {
        'type': 'png',
        'action': 'download',
        'filename': 'protein_network'
    }
