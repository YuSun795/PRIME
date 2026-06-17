import json
import math
from urllib import error, request

import dash
from dash import Input, Output, State, callback, dash_table, dcc, html
import dash_bootstrap_components as dbc
from dash_iconify import DashIconify
import pandas as pd
import plotly.graph_objects as go


dash.register_page(__name__)


_SOURCE_FULL_NAMES = {
    'GO:MF': 'Gene Ontology: Molecular Function',
    'GO:BP': 'Gene Ontology: Biological Process',
    'GO:CC': 'Gene Ontology: Cellular Component',
    'KEGG': 'KEGG Pathway',
    'REAC': 'Reactome Pathways',
    'WP': 'WikiPathways',
    'TF': 'Transcription Factor Targets',
    'MIRNA': 'miRNA Targets',
    'HPA': 'Human Protein Atlas',
    'CORUM': 'CORUM Protein Complexes',
    'HP': 'Human Phenotype Ontology',
}


def _format_source_label(source_code):
    full_name = _SOURCE_FULL_NAMES.get(source_code)
    if full_name:
        return f'{full_name} ({source_code})'
    return source_code


def _format_overlap_names(raw_overlap, source_code=None, max_items=25):
    def _flatten_values(value):
        if isinstance(value, (list, tuple, set)):
            flattened = []
            for item in value:
                flattened.extend(_flatten_values(item))
            return flattened
        return [value]

    if raw_overlap is None:
        return 'N/A'

    if isinstance(raw_overlap, float) and pd.isna(raw_overlap):
        return 'N/A'

    if isinstance(raw_overlap, (list, tuple, set)):
        names = [str(item).strip() for item in _flatten_values(raw_overlap) if str(item).strip()]
    else:
        overlap_text = str(raw_overlap).strip()
        if not overlap_text:
            return 'N/A'

        if overlap_text.startswith('[') and overlap_text.endswith(']'):
            overlap_text = overlap_text[1:-1]

        overlap_text = overlap_text.replace(';', ',')
        names = [part.strip().strip('"').strip("'") for part in overlap_text.split(',') if part.strip()]

    if not names:
        return 'N/A'

    # Remove known non-protein tokens returned by g:Profiler in intersections.
    invalid_tokens = set(_SOURCE_FULL_NAMES.keys())
    if source_code:
        invalid_tokens.add(str(source_code))
    filtered_names = [
        name for name in names
        if name not in invalid_tokens and not name.startswith('query_')
    ]

    if not filtered_names:
        return 'N/A'

    # Keep order while removing duplicates.
    unique_names = list(dict.fromkeys(filtered_names))
    if len(unique_names) > max_items:
        shown = ', '.join(unique_names[:max_items])
        return f'{shown}, ... (+{len(unique_names) - max_items} more)'

    return ', '.join(unique_names)


def _extract_overlap_genes(raw_overlap, query_genes):
    if not query_genes or raw_overlap is None:
        return []

    if not isinstance(raw_overlap, (list, tuple)):
        return []

    overlap_genes = []
    for idx, evidence in enumerate(raw_overlap):
        if idx >= len(query_genes):
            break

        # g:Profiler intersections is aligned to the original query order.
        if isinstance(evidence, (list, tuple, set, dict)):
            has_overlap = bool(evidence)
        else:
            has_overlap = bool(str(evidence).strip())

        if has_overlap:
            overlap_genes.append(str(query_genes[idx]).strip())

    return list(dict.fromkeys([gene for gene in overlap_genes if gene]))


def _get_overlap_label(row, query_genes, max_items=25):
    overlap_genes = _extract_overlap_genes(row.get('intersections'), query_genes)
    if overlap_genes:
        if len(overlap_genes) > max_items:
            shown = ', '.join(overlap_genes[:max_items])
            return f'{shown}, ... (+{len(overlap_genes) - max_items} more)'
        return ', '.join(overlap_genes)

    return _format_overlap_names(row.get('intersections'), source_code=row.get('source'), max_items=max_items)


layout = [
    dcc.Store(id='gp-results-store'),
    dcc.Download(id='gp-download-csv'),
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
                        html.A(className='nav-link active', href='functional', children=[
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
    ]),
    dbc.Container([
        dbc.Row([
            dbc.Col(dbc.Card([
                dbc.CardHeader('Run Functional Profiling'),
                dbc.CardBody([
                    dbc.Label('Organism'),
                    dbc.Input(
                        id='gp-organism',
                        type='text',
                        value='hsapiens',
                        placeholder='Example: hsapiens, mmusculus'
                    ),
                    html.Div([
                        'Example: hsapiens, mmusculus, Saccharomyces cerevisiae, etc. See the ',
                        html.A('g:Profiler documentation',
                               href='https://biit.cs.ut.ee/gprofiler/page/organism-list',
                               target='_blank',
                               style={'color': '#1E88E5'}),
                        ' for supported organisms and their codes.'
                    ], style={'fontSize': '12px', 'color': '#666', 'marginTop': '10px'}),
                    html.Br(),
                    dbc.Label('Gene Names (one per line, comma, space, or tab separated)'),
                    dcc.Textarea(
                        id='gp-gene-input',
                        style={'width': '100%', 'height': '180px'},
                        placeholder='TP53\nBRCA1\nEGFR'
                    ),
                    dbc.Button(
                        'Example',
                        id='gp-load-example-btn',
                        color='secondary',
                        outline=True,
                        size='sm',
                        style={'marginTop': '6px', 'marginBottom': '6px'}
                    ),
                    html.Br(),
                    dbc.Button('Run Profiling', id='gp-run-btn', color='primary'),
                    html.Div(
                        'Top 200 rows are shown. Use your browser table filters to narrow down.',
                        style={'fontSize': '12px', 'color': '#666', 'marginTop': '10px'}
                    ),
                    html.Br(),
                    dbc.Label('Filter Sources'),
                    dcc.Dropdown(
                        id='gp-source-filter',
                        options=[],
                        value=[],
                        multi=True,
                        placeholder='Run profiling first, then select sources'
                    ),
                    html.Div(id='gp-status', style={'marginTop': '10px'})
                ])
            ]), width=4),
            dbc.Col(dbc.Card([
                dbc.CardHeader('Functional Profiling Results'),
                dbc.CardBody([
                    dcc.Graph(id='gp-summary-plot', style={'height': '500px'}),
                    html.Hr(),
                    dbc.Button(
                        [DashIconify(icon='mdi:download', width=18, height=18, style={'marginRight': '6px'}), 'Download CSV'],
                        id='gp-download-btn',
                        color='secondary',
                        outline=True,
                        size='sm',
                        style={'marginBottom': '10px'}
                    ),
                    html.Div(id='gp-results-table')
                ])
            ]), width=8)
        ], className='mt-4 mb-4'),
        html.Hr(),
        html.Div([
            'Functional profiling powered by ',
            html.A('g:Profiler', href='https://biit.cs.ut.ee/gprofiler/', target='_blank', style={'color': '#1E88E5'}),
            '. Please cite: Kolberg L, Raudvere U, Kuzmin I, Adler P, Vilo J, Peterson H (2023). ',
            html.Em('g:Profiler — interoperable web service for functional enrichment analysis and gene identifier mapping'),
            '. Nucleic Acids Research, 51(W1), W207–W212. ',
            html.A('https://doi.org/10.1093/nar/gkad347', href='https://doi.org/10.1093/nar/gkad347', target='_blank', style={'color': '#1E88E5'}),
            '.'
        ], style={'fontSize': '12px', 'color': '#666', 'textAlign': 'center', 'marginBottom': '20px'})
    ], fluid=True)
]


def _parse_gene_input(raw_value):
    if not raw_value:
        return []
    tokens = []
    for line in raw_value.replace(',', ' ').replace('\t', ' ').splitlines():
        tokens.extend(line.split())
    cleaned = [token.strip() for token in tokens if token.strip()]
    # Keep order while removing duplicates.
    return list(dict.fromkeys(cleaned))


def _build_results_table(df):
    return dash_table.DataTable(
        columns=[{'name': column, 'id': column} for column in df.columns],
        data=df.to_dict('records'),
        page_size=20,
        sort_action='native',
        filter_action='native',
        style_table={'overflowX': 'auto'},
        style_cell={
            'textAlign': 'left',
            'padding': '8px',
            'fontSize': '12px',
            'maxWidth': '260px',
            'whiteSpace': 'normal'
        },
        style_header={'fontWeight': 'bold', 'backgroundColor': '#f8f9fa'}
    )


def _empty_summary_figure(message='Run profiling to see summary plot.'):
    fig = go.Figure()
    fig.add_annotation(
        x=0.5,
        y=0.5,
        xref='paper',
        yref='paper',
        text=message,
        showarrow=False,
        font={'size': 16, 'color': '#666'}
    )
    fig.update_xaxes(visible=False)
    fig.update_yaxes(visible=False)
    fig.update_layout(
        template='plotly_white',
        margin={'l': 20, 'r': 20, 't': 30, 'b': 20},
        plot_bgcolor='#f5f5f5',
        paper_bgcolor='#f5f5f5'
    )
    return fig


def _build_summary_figure(result_df, query_genes=None):
    if result_df.empty or 'source' not in result_df.columns or 'p_value' not in result_df.columns:
        return _empty_summary_figure('No plot-ready enrichment terms were returned.')

    plot_df = result_df.copy()
    plot_df = plot_df[pd.to_numeric(plot_df['p_value'], errors='coerce') > 0]
    if plot_df.empty:
        return _empty_summary_figure('Returned terms do not include valid p-values.')

    plot_df['p_value'] = pd.to_numeric(plot_df['p_value'], errors='coerce')
    plot_df = plot_df.dropna(subset=['p_value', 'source'])
    if plot_df.empty:
        return _empty_summary_figure('Returned terms do not include valid p-values and sources.')

    plot_df['source'] = plot_df['source'].astype(str)
    plot_df = plot_df.sort_values(['source', 'p_value']).reset_index(drop=True)

    cap = 16
    plot_df['neg_log10_p'] = -plot_df['p_value'].map(math.log10)
    capped_count = int((plot_df['neg_log10_p'] > cap).sum())
    plot_df['neg_log10_p_capped'] = plot_df['neg_log10_p'].clip(upper=cap)

    if 'intersection_size' in plot_df.columns:
        intersection = pd.to_numeric(plot_df['intersection_size'], errors='coerce').fillna(1)
        size_max = float(intersection.max()) if len(intersection) > 0 else 1.0
        size_max = size_max if size_max > 0 else 1.0
        plot_df['bubble_size'] = 8 + (intersection / size_max) * 14
    else:
        plot_df['bubble_size'] = 12

    palette = {
        'GO:MF': '#FF1744',
        'GO:BP': '#FF9100',
        'GO:CC': '#00B0FF',
        'KEGG': '#00E676',
        'REAC': '#3D5AFE',
        'WP': '#00E5FF',
        'TF': '#D500F9',
        'MIRNA': '#AEEA00',
        'HPA': '#FF6D00',
        'CORUM': '#F50057',
        'HP': '#651FFF'
    }

    sources = list(plot_df['source'].drop_duplicates())
    fig = go.Figure()

    x_tick_vals = []
    x_tick_text = []
    shapes = []
    annotations = []

    cursor = 0
    gap = 1
    for source in sources:
        subset = plot_df[plot_df['source'] == source].copy()
        n = len(subset)
        x_positions = list(range(cursor, cursor + n))
        plot_df.loc[subset.index, 'x_pos'] = x_positions

        color = palette.get(source, '#7f7f7f')
        text_col = subset['name'] if 'name' in subset.columns else subset['source']
        native_col = subset['native'] if 'native' in subset.columns else [''] * n
        if 'intersections' in subset.columns:
            overlap_col = subset['intersections']
        elif 'intersection' in subset.columns:
            overlap_col = subset['intersection']
        elif 'query' in subset.columns:
            overlap_col = subset['query']
        else:
            overlap_col = [''] * n

        row_records = subset.to_dict('records')
        overlap_text_col = [_get_overlap_label(row, query_genes or []) for row in row_records]
        overlap_size_col = subset['intersection_size'] if 'intersection_size' in subset.columns else [0] * n
        hover_text = [
            (
                f"{source}: {term}<br>ID: {native}<br>-log10(p): {pval:.3f}<br>"
                f"Overlap proteins: {overlap_text if overlap_text != 'N/A' else f'Not provided by API (overlap size: {int(size)})'}"
            )
            for term, native, pval, overlap_text, size in zip(
                text_col, native_col, subset['neg_log10_p'], overlap_text_col, overlap_size_col
            )
        ]

        fig.add_trace(go.Scatter(
            x=x_positions,
            y=subset['neg_log10_p_capped'],
            mode='markers',
            marker={
                'size': subset['bubble_size'],
                'color': color,
                'line': {'color': '#ffffff', 'width': 0.8},
                'opacity': 0.9
            },
            name=source,
            text=hover_text,
            hovertemplate='%{text}<extra></extra>'
        ))

        start = cursor - 0.45
        end = cursor + n - 0.55
        center = (start + end) / 2
        x_tick_vals.append(center)
        x_tick_text.append(f"{source} ({n})")
        shapes.append({
            'type': 'rect',
            'xref': 'x',
            'yref': 'paper',
            'x0': start,
            'x1': end,
            'y0': -0.045,
            'y1': -0.01,
            'line': {'width': 0},
            'fillcolor': color,
            'layer': 'below'
        })

        if not subset.empty:
            top_idx = subset['neg_log10_p'].idxmax()
            top_row = subset.loc[top_idx]
            annotations.append({
                'x': plot_df.loc[top_idx, 'x_pos'],
                'y': min(float(top_row['neg_log10_p_capped']) + 0.35, cap + 0.7),
                'text': str(top_row['native']) if 'native' in top_row else '',
                'showarrow': False,
                'font': {'size': 10, 'color': '#1f1f1f'}
            })

        cursor += n + gap

    fig.update_layout(
        template='plotly_white',
        margin={'l': 60, 'r': 20, 't': 25, 'b': 120},
        plot_bgcolor='#f2f2f2',
        paper_bgcolor='#f2f2f2',
        legend={'orientation': 'h', 'yanchor': 'bottom', 'y': 1.02, 'xanchor': 'left', 'x': 0},
        shapes=shapes,
        annotations=annotations
    )

    max_x = max(plot_df['x_pos']) if not plot_df.empty else 1
    fig.update_xaxes(
        range=[-1, max_x + 1],
        tickmode='array',
        tickvals=x_tick_vals,
        ticktext=x_tick_text,
        tickangle=30,
        showgrid=False,
        zeroline=False
    )
    fig.update_yaxes(
        title='-log10(p-value)',
        range=[0, cap + 0.9],
        gridcolor='#d7d7d7',
        griddash='dot'
    )

    if capped_count > 0:
        fig.add_annotation(
            x=0.995,
            y=0.995,
            xref='paper',
            yref='paper',
            text=f'{capped_count} values above this threshold are capped',
            showarrow=False,
            xanchor='right',
            yanchor='top',
            font={'size': 12, 'color': '#7a7a7a'}
        )

    return fig


@callback(
    Output('gp-results-store', 'data'),
    Output('gp-status', 'children'),
    Output('gp-source-filter', 'options'),
    Output('gp-source-filter', 'value'),
    Input('gp-run-btn', 'n_clicks'),
    State('gp-gene-input', 'value'),
    State('gp-organism', 'value'),
    prevent_initial_call=True
)
def run_gprofiler(n_clicks, gene_input, organism):
    genes = _parse_gene_input(gene_input)
    if not genes:
        return None, dbc.Alert('Please provide at least one gene name.', color='warning'), [], []

    payload = {
        'organism': (organism or 'hsapiens').strip(),
        'query': genes,
    }

    req = request.Request(
        'https://biit.cs.ut.ee/gprofiler/api/gost/profile/',
        data=json.dumps(payload).encode('utf-8'),
        headers={'Content-Type': 'application/json'},
        method='POST'
    )

    try:
        with request.urlopen(req, timeout=60) as response:
            response_data = json.loads(response.read().decode('utf-8'))
    except error.HTTPError as http_error:
        details = http_error.read().decode('utf-8', errors='ignore')
        return None, dbc.Alert(
            f'g:Profiler API error ({http_error.code}): {details[:500]}',
            color='danger'
        ), [], []
    except Exception as exc:
        return None, dbc.Alert(f'Failed to call g:Profiler API: {str(exc)}', color='danger'), [], []

    result_rows = response_data.get('result', [])
    if not result_rows:
        return {'rows': [], 'query_genes': genes}, dbc.Alert('Request succeeded, but no enrichment terms were found.', color='info'), [], []

    result_df = pd.DataFrame(result_rows)
    sources = sorted(result_df['source'].dropna().astype(str).unique().tolist()) if 'source' in result_df.columns else []
    source_options = [{'label': _format_source_label(source), 'value': source} for source in sources]

    status = dbc.Alert(
        f'Found {len(result_rows)} enriched terms for {len(genes)} genes. Use source filter to focus on categories.',
        color='success'
    )
    return {'rows': result_rows, 'query_genes': genes}, status, source_options, sources


@callback(
    Output('gp-results-table', 'children'),
    Output('gp-summary-plot', 'figure'),
    Input('gp-results-store', 'data'),
    Input('gp-source-filter', 'value')
)
def update_filtered_views(result_payload, selected_sources):
    query_genes = []
    result_rows = result_payload
    if isinstance(result_payload, dict):
        result_rows = result_payload.get('rows', [])
        query_genes = result_payload.get('query_genes', []) or []

    if not result_rows:
        return html.Div('No results yet.'), _empty_summary_figure()

    result_df = pd.DataFrame(result_rows)
    filtered_df = result_df.copy()
    if selected_sources:
        filtered_df = filtered_df[filtered_df['source'].astype(str).isin(selected_sources)]

    if filtered_df.empty:
        return html.Div('No rows match the selected source filters.'), _empty_summary_figure('No rows for selected sources.')

    filtered_df['overlap_proteins'] = filtered_df.apply(
        lambda row: _get_overlap_label(row, query_genes, max_items=40), axis=1
    )

    preferred_columns = [
        'source', 'native', 'name', 'p_value', 'term_size', 'query_size',
        'intersection_size', 'overlap_proteins', 'effective_domain_size', 'precision', 'recall'
    ]
    columns_to_show = [column for column in preferred_columns if column in filtered_df.columns]
    if not columns_to_show:
        columns_to_show = list(filtered_df.columns)

    display_df = filtered_df[columns_to_show].copy()
    if 'p_value' in display_df.columns:
        display_df = display_df.sort_values('p_value', ascending=True)
    display_df = display_df.head(200)
    display_df = display_df.rename(columns={'native': 'Term ID', 'name': 'Term Name', 'source': 'Source', 'p_value': 'p-value',
                                            'term_size': 'Term Size', 'query_size': 'Query Size', 'intersection_size': 'Overlap',
                                            'overlap_proteins': 'Overlap Proteins', 'effective_domain_size': 'Effective Domain Size',
                                            'precision': 'Precision', 'recall': 'Recall'})

    return _build_results_table(display_df), _build_summary_figure(filtered_df, query_genes=query_genes)


_EXAMPLE_GENES = [
    'AMPH', 'ANAPC1', 'ANAPC10', 'ANAPC16', 'ANAPC2', 'ANAPC4', 'ANAPC5', 'ANAPC7',
    'AP2A1', 'AP2A2', 'AP2B1', 'AP2M1', 'AP2S1', 'BIN1', 'CDC16', 'CDC23', 'CDC26',
    'CDC27', 'CLINT1', 'CLTA', 'CLTB', 'CLTC', 'FZR1', 'PIK3C2A', 'PIK3C2B',
    'PLGRKT', 'RIN2', 'RIN3', 'RUNDC3A', 'RUSC1', 'SEC16A', 'SELENON', 'SMCHD1',
    'SYNJ2', 'TIMM17B', 'TIMM21', 'TIMM23', 'TOMM22', 'TOMM40', 'TOMM40L'
]


@callback(
    Output('gp-gene-input', 'value'),
    Input('gp-load-example-btn', 'n_clicks'),
    prevent_initial_call=True
)
def load_example_genes(n_clicks):
    return '\n'.join(_EXAMPLE_GENES)


@callback(
    Output('gp-download-csv', 'data'),
    Input('gp-download-btn', 'n_clicks'),
    State('gp-results-store', 'data'),
    State('gp-source-filter', 'value'),
    prevent_initial_call=True
)
def download_results(n_clicks, result_payload, selected_sources):
    query_genes = []
    result_rows = result_payload
    if isinstance(result_payload, dict):
        result_rows = result_payload.get('rows', [])
        query_genes = result_payload.get('query_genes', []) or []

    if not result_rows:
        return dash.no_update

    result_df = pd.DataFrame(result_rows)
    filtered_df = result_df.copy()
    if selected_sources:
        filtered_df = filtered_df[filtered_df['source'].astype(str).isin(selected_sources)]

    if filtered_df.empty:
        return dash.no_update

    filtered_df['overlap_proteins'] = filtered_df.apply(
        lambda row: _get_overlap_label(row, query_genes, max_items=40), axis=1
    )

    preferred_columns = [
        'source', 'native', 'name', 'p_value', 'term_size', 'query_size',
        'intersection_size', 'overlap_proteins', 'effective_domain_size', 'precision', 'recall'
    ]
    columns_to_show = [column for column in preferred_columns if column in filtered_df.columns]
    if not columns_to_show:
        columns_to_show = list(filtered_df.columns)

    download_df = filtered_df[columns_to_show].copy()
    if 'p_value' in download_df.columns:
        download_df = download_df.sort_values('p_value', ascending=True)
    download_df = download_df.rename(columns={
        'native': 'Term ID', 'name': 'Term Name', 'source': 'Source', 'p_value': 'p-value',
        'term_size': 'Term Size', 'query_size': 'Query Size', 'intersection_size': 'Overlap',
        'overlap_proteins': 'Overlap Proteins', 'effective_domain_size': 'Effective Domain Size',
        'precision': 'Precision', 'recall': 'Recall'
    })

    return dcc.send_data_frame(download_df.to_csv, 'functional_profiling_results.csv', index=False)