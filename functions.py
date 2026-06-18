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
import math
from scipy.stats import t
from statsmodels.stats.multitest import fdrcorrection
import re
from itertools import combinations
r_path = os.path.join(os.path.dirname(__file__), "EB_Test.R")

TMP_DIR = "Results"

def cleanup_tmp():
    if os.path.exists(TMP_DIR):
        for f in glob.glob(os.path.join(TMP_DIR, "*")):
            try:
                os.remove(f)
            except:
                pass

def parse_contents(contents, filename):
    if not filename:
        return html.Div(['There was an error processing this file.'])

    normalized_filename = filename.lower()
    if 'report.unique_genes_matrix.tsv' in normalized_filename:
        message = 'Unique Genes Matrix File Uploaded'
    elif 'report.tsv' in normalized_filename or 'report.parquet' in normalized_filename:
        message = 'Report File Uploaded'
    elif 'annotation.csv' in normalized_filename:
        message = 'Annotation File Uploaded'
    else:
        message = 'Please check the files you uploaded'

    return html.Div([
        html.H5(message)
    ])

def _decode_upload_contents(contents):
    _, content_string = contents.split(',', 1)
    return base64.b64decode(content_string)

def _read_upload_header(decoded, filename):
    normalized_filename = filename.lower()
    if normalized_filename.endswith(('.xls', '.xlsx')):
        return pd.read_excel(io.BytesIO(decoded), nrows=0)
    if normalized_filename.endswith('.csv'):
        return pd.read_csv(io.BytesIO(decoded), nrows=0)
    if normalized_filename.endswith(('.tsv', '.txt')):
        return pd.read_csv(io.BytesIO(decoded), sep='\t', nrows=0)
    if normalized_filename.endswith('.parquet'):
        return pd.read_parquet(io.BytesIO(decoded))
    raise ValueError('Unsupported file type.')

def _read_decoded_upload_table(decoded, filename, usecols=None):
    normalized_filename = filename.lower()
    if normalized_filename.endswith(('.xls', '.xlsx')):
        return pd.read_excel(io.BytesIO(decoded), usecols=usecols)
    if normalized_filename.endswith('.csv'):
        return pd.read_csv(io.BytesIO(decoded), usecols=usecols)
    if normalized_filename.endswith('.parquet'):
        read_kwargs = {'columns': usecols} if usecols is not None else {}
        return pd.read_parquet(io.BytesIO(decoded), **read_kwargs)
    if normalized_filename.endswith(('.tsv', '.txt')):
        return pd.read_csv(io.BytesIO(decoded), sep='\t', usecols=usecols)
    raise ValueError('Unsupported file type.')

def _collect_unique_upload_values(decoded, filename, column_names, chunk_size=50000):
    normalized_filename = filename.lower()
    selected_columns = list(column_names)
    unique_values = {column: set() for column in selected_columns}

    if not selected_columns:
        return {column: [] for column in column_names}

    if normalized_filename.endswith('.csv'):
        reader = pd.read_csv(io.BytesIO(decoded), usecols=selected_columns, chunksize=chunk_size)
        for chunk in reader:
            for column in selected_columns:
                unique_values[column].update(chunk[column].dropna().astype(str).tolist())
    elif normalized_filename.endswith(('.tsv', '.txt')):
        reader = pd.read_csv(io.BytesIO(decoded), sep='\t', usecols=selected_columns, chunksize=chunk_size)
        for chunk in reader:
            for column in selected_columns:
                unique_values[column].update(chunk[column].dropna().astype(str).tolist())
    elif normalized_filename.endswith(('.xls', '.xlsx')):
        df = pd.read_excel(io.BytesIO(decoded), usecols=selected_columns)
        for column in selected_columns:
            unique_values[column].update(df[column].dropna().astype(str).tolist())
    elif normalized_filename.endswith('.parquet'):
        df = pd.read_parquet(io.BytesIO(decoded), columns=selected_columns)
        for column in selected_columns:
            unique_values[column].update(df[column].dropna().astype(str).tolist())
    else:
        raise ValueError('Unsupported file type.')

    return {column: sorted(values) for column, values in unique_values.items()}

def _save_uploaded_results_file(decoded, filename, save_path, chunk_size=50000):
    normalized_filename = filename.lower()

    if normalized_filename.endswith('.csv'):
        with open(save_path, 'wb') as output_file:
            output_file.write(decoded)
        return

    if normalized_filename.endswith(('.tsv', '.txt')):
        first_chunk = True
        for chunk in pd.read_csv(io.BytesIO(decoded), sep='\t', chunksize=chunk_size):
            chunk.to_csv(save_path, mode='w' if first_chunk else 'a', index=False, header=first_chunk)
            first_chunk = False
        return

    if normalized_filename.endswith(('.xls', '.xlsx')):
        pd.read_excel(io.BytesIO(decoded)).to_csv(save_path, index=False)
        return

    if normalized_filename.endswith('.parquet'):
        pd.read_parquet(io.BytesIO(decoded)).to_csv(save_path, index=False)
        return

    raise ValueError('Unsupported file type.')

def _process_result_upload(contents, filename):
    if contents is None:
        empty_message = html.Div('No file uploaded or no columns found.')
        return empty_message, [], []

    try:
        decoded = _decode_upload_contents(contents)
        header_df = _read_upload_header(decoded, filename)
        columns = list(header_df.columns)
        baits = sorted({column.split('_')[0] for column in columns if 'p_value' in column})
        savename = "_".join(baits) + "_results.csv"
        save_path = os.path.join(os.path.dirname(__file__), f"Results/{savename}")
        _save_uploaded_results_file(decoded, filename, save_path)

        option_columns = [column for column in ['Genes', 'Protein.Group'] if column in columns]
        unique_values = _collect_unique_upload_values(decoded, filename, option_columns)
        gene_names = unique_values.get('Genes', [])
        uniprot_ids = unique_values.get('Protein.Group', [])
        bait_data = [[bait, bait] for bait in baits]

        card = dbc.Card([
                    dbc.CardHeader("Select Bait to show the results"),
                    dbc.CardBody([
                        dmc.RadioGroup(
                            id='baits_result',
                            children=dmc.Group([dmc.Radio(l, value=k) for k, l in bait_data], my=10),
                            value=baits[0] if baits else None,
                            mb=10,
                            ),
                        dmc.Button("Apply", id='btn_result_bait',
                                   variant="gradient",
                                   gradient={"from": "orange", "to": "red"})
                    ])
                ])
        return card, gene_names, uniprot_ids
    except Exception as e:
        error_message = html.Div(f"Error parsing file: {str(e)}")
        return error_message, [], []

# Check baits in the experiment
def checkbox_ui(contents, filename):
    if contents is None or not filename:
        return html.Div("No file uploaded or no columns found.")
    normalized_filename = filename.lower()
    if 'annotation' in normalized_filename:
        try:
            df = checkbox_table(contents, filename)
            if df is None:
                return html.Div("Unsupported file type.")
            df = df[df['Control'] == False]
            baits = sorted({val.split('_')[0] for val in df.iloc[:, 1].dropna().tolist()})

            return dbc.Checklist(
                id='baits',
                options=[{'label': b, 'value': b} for b in baits],
                value=[],
                inline=False,
                labelCheckedClassName='fw-bold',
                inputCheckedClassName='me-2',
                className='mt-2'
            )
        except Exception as e:
            return html.Div(f"Error parsing file: {str(e)}")

def checkbox_ui_result(contents, filename):
    card, _, _ = _process_result_upload(contents, filename)
    return card
        
def update_protein_labels(contents, filename):
    if contents is None:
        return html.Div("No file uploaded or no columns found.")
    else:
        try:
            content_type, content_string = contents.split(',')
            decoded = base64.b64decode(content_string)
            if filename.endswith('.xls') or filename.endswith('.xlsx'):
                df = pd.read_excel(io.BytesIO(decoded),header=None)
            elif filename.endswith('.csv'):
                df = pd.read_csv(io.StringIO(decoded.decode('utf-8')),header=None)
            elif filename.endswith('.tsv') or filename.endswith('.txt'):
                df = pd.read_csv(io.StringIO(decoded.decode('utf-8')), sep='\t',header=None)
            else:
                return html.Div("Unsupported file type.")
            value=str(', '.join(df[0].dropna().unique().tolist()))
            return value
        except Exception as e:
            return html.Div(f"Error parsing file: {str(e)}")

def update_protein_name(contents, filename):
    if contents is None:
        return [], []
    try:
        decoded = _decode_upload_contents(contents)
        header_df = _read_upload_header(decoded, filename)
        if 'Genes' not in list(header_df.columns):
            print("P Required columns not found")
            return []
        return _collect_unique_upload_values(decoded, filename, ['Genes']).get('Genes', [])
    except Exception as e:
        print("Error parsing file:", e)
        return []

def update_uniprot_id(contents, filename):
    if contents is None:
        return [], []
    try:
        decoded = _decode_upload_contents(contents)
        header_df = _read_upload_header(decoded, filename)
        if 'Protein.Group' not in list(header_df.columns):
            print("U Required columns not found")
            return []
        return _collect_unique_upload_values(decoded, filename, ['Protein.Group']).get('Protein.Group', [])
    except Exception as e:
        print("Error parsing file:", e)
        return []

def checkbox_table(contents, filename, usecols=None):
    """Decode uploaded file and return a pandas DataFrame or None on failure."""
    if contents is None or filename is None:
        # No file uploaded
        return None

    try:
        decoded = _decode_upload_contents(contents)
        return _read_decoded_upload_table(decoded, filename, usecols=usecols)
    except Exception as e:
        # Log error for debugging, but keep None-return contract for callers.
        print(f"Error parsing file {filename}: {e}", flush=True)
        return None


def build_gene_series(protein_series: pd.Series) -> pd.Series:
    """
    Extract gene names from protein IDs.
    For HUMAN proteins (e.g., 'sp|Q9Y6X3-2|SCC4_HUMAN'): Format is GENE_NAME-isoform (e.g., 'SCC4-2')
    For others (e.g., 'sp|Q9Y6X3-2|...'): Use second pipe-separated component (e.g., 'Q9Y6X3-2')
    """
    def extract_gene(protein_str):
        parts = str(protein_str).split('|')
        if 'HUMAN' in protein_str:
            # For HUMAN proteins: extract gene name from last component and isoform from second component
            if len(parts) >= 3:
                gene_name = parts[2].split('_')[0]  # 'SCC4_HUMAN' -> 'SCC4'
                isoform = ''
                if '-' in parts[1]:
                    isoform = parts[1].split('-')[-1]    # 'Q9Y6X3-2' -> '2'
                    return f'{gene_name}-{isoform}'
                else:
                    return gene_name
            
        else:
            # For non-HUMAN: use second pipe-separated component directly
            if len(parts) > 1:
                return parts[1]
        return str(protein_str)
    
    return protein_series.astype(str).apply(extract_gene)


def format_dda_result(input_csv: str, output_csv: str, annotation_csv: str = None, log_base: float = 2.0) -> None:
    data = pd.read_csv(input_csv)

    required_cols = {"Protein", "originalRUN", "LogIntensities"}
    missing = [c for c in required_cols if c not in data.columns]
    if missing:
        raise ValueError(f"Missing required columns: {', '.join(missing)}")

    data["Genes"] = build_gene_series(data["Protein"])
    
    # Map originalRUN to Run using annotation file if provided
    if annotation_csv and os.path.exists(annotation_csv):
        annotation = pd.read_csv(annotation_csv)
        if 'File Name' in annotation.columns and 'Run' in annotation.columns:
            run_mapping = dict(zip(annotation['File Name'].astype(str), annotation['Run'].astype(str)))
            data["Runs"] = data["originalRUN"].astype(str).map(run_mapping)
            # Fallback for unmapped values: use the original parsing logic
            data["Runs"] = data["Runs"].fillna(
                data["originalRUN"].astype(str).str.split("_").str[:3].str.join("_")
            )
        else:
            # Fallback if annotation doesn't have expected columns
            data["Runs"] = data["originalRUN"].astype(str).str.split("_").str[:3].str.join("_")
    else:
        # Fallback if no annotation file provided
        data["Runs"] = data["originalRUN"].astype(str).str.split("_").str[:3].str.join("_")

    data = data[["Genes", "Runs", "LogIntensities"]]
    data["LogIntensities"] = pd.to_numeric(data["LogIntensities"], errors="coerce")
    data = data.dropna(subset=["LogIntensities"])

    pivot_df = data.pivot_table(
        index=["Genes"],
        columns="Runs",
        values="LogIntensities"
    ).reset_index()

    # Convert back from log space to original intensity scale.
    if pivot_df.shape[1] > 1:
        pivot_df.iloc[:, 1:] = log_base ** pivot_df.iloc[:, 1:]

    pivot_df.to_csv(output_csv, index=False)

def handle_upload(contents, filenames):
    if isinstance(contents, str):
        contents = [contents]
        filenames = [filenames]
    upload_output = [parse_contents(c, n) for c, n in zip(contents, filenames)]
    checkbox_output = [checkbox_ui(c, n) for c, n in zip(contents, filenames)]
    return upload_output, checkbox_output

def handle_upload_result(contents, filenames):
    if isinstance(contents, str):
        contents = [contents]
        filenames = [filenames]
    processed_uploads = [_process_result_upload(c, n) for c, n in zip(contents, filenames)]
    checkbox_output = [upload[0] for upload in processed_uploads]
    protein_options = [upload[1] for upload in processed_uploads]
    uniport_options = [upload[2] for upload in processed_uploads]
    return checkbox_output, protein_options[0], uniport_options[0]

def handle_upload_result_label_protein(contents, filenames):
    if isinstance(contents, str):
        contents = [contents]
        filenames = [filenames]
    protein_list = [update_protein_labels(c, n) for c, n in zip(contents, filenames)]
    return protein_list[0]

def conditions_ui(contents, filename):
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
            df_filtered = df.drop_duplicates(subset=['Condition'])
            mapping = dict(zip(df_filtered["Runs"],df_filtered["Condition"]))
            values = []
            for key, value in mapping.items():
                values.append(key.split('_R')[0])
            return html.Div([
                            dbc.InputGroup([
                                dbc.Label("Conditions", html_for="conditions"),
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
                            id='condition_direction',
                            options=[
                                    {"label": f"{values[0]} vs. {values[1]}", "value": 1},
                                    {"label":f"{values[1]} vs. {values[0]}", "value": 2},
                                            ],
                            value=1,
                            inline=False,
                            labelCheckedClassName='fw-bold',
                            inputCheckedClassName='me-2',
                            className='mt-2'
                            )])
        except Exception as e:
            return html.Div(f"Error parsing file: {str(e)}")

def handle_upload_cond(contents, filenames):
        if isinstance(contents, str):
            contents = [contents]
            filenames = [filenames]
        upload_output = [parse_contents(c, n) for c, n in zip(contents, filenames)]
        checkbox_output = [checkbox_ui(c, n) for c, n in zip(contents, filenames)]
        return upload_output, checkbox_output

def conditions_making(baits_value):
    if len(baits_value) != 2:
        return html.Div("Please select exactly two baits for condition comparison.")
    else:
        return html.Div([
                            dbc.InputGroup([
                                dbc.Label("Conditions", html_for="conditions"),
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
                            id='condition_direction',
                            options=[
                                    {"label": f"{baits_value[0]} vs. {baits_value[1]}", "value": 1},
                                    {"label":f"{baits_value[1]} vs. {baits_value[0]}", "value": 2},
                                            ],
                            value=1,
                            inline=False,
                            labelCheckedClassName='fw-bold',
                            inputCheckedClassName='me-2',
                            className='mt-2'
                            )])

def show_results_normal_IP(contents,filename,n_clicks, median_filter, allow_nas,psm_cutoff, normalization,baits):
    if n_clicks is None:
        raise PreventUpdate
    tmp_save_path = os.path.join(os.path.dirname(__file__), "tmp/")
    result_save_path = os.path.join(os.path.dirname(__file__), "Results/")
    filename_to_index = {name: index for index, name in enumerate(filename)}
    annotation_index = next(
        (i for i, val in enumerate(filename) if '.tsv' not in val),
        None 
    )
    baits_value = baits[0]['props']['value']
    annotation_data = checkbox_table(contents[annotation_index], filename[annotation_index])
    raw_data = checkbox_table(contents[filename_to_index['report.unique_genes_matrix.tsv']], filename[filename_to_index['report.unique_genes_matrix.tsv']])
    report_usecols = ['Genes', 'Run', 'Protein.Group']
    if 'report.tsv' in filename_to_index:
        report_data = checkbox_table(contents[filename_to_index['report.tsv']], filename[filename_to_index['report.tsv']], usecols=report_usecols)
    else:
        report_data = checkbox_table(contents[filename_to_index['report.parquet']], filename[filename_to_index['report.parquet']], usecols=report_usecols)
    if raw_data is None or annotation_data is None or report_data is None or len(baits_value) == 0:
        raise PreventUpdate
    else:
        column_dict = dict(zip(annotation_data.iloc[:,0], annotation_data.iloc[:,1]))
        data = raw_data.rename(columns=column_dict)
        control_columns = data.columns[data.columns.isin(annotation_data[annotation_data['Control']==True]['Runs'].tolist())].tolist()
        control_name = control_columns[0].split('_')[0]
        filtered_baits = [item for item in data.columns if any(bait in item for bait in baits_value)]
        selected_data = data.loc[:,['Genes'] + filtered_baits + control_columns]
        if median_filter == 0:
            dataframe = get_final_data(selected_data,control_columns,'OST',filter_on=False)
        else:
            dataframe = get_final_data(selected_data,control_columns,'OST',median_filter_threshold = 4 - allow_nas, median_filter_cutoff = median_filter/100,allow_nas=allow_nas,filter_on=True)
        EB_data = dataframe.iloc[:,0:1]
        for bait in baits_value:
            df_split = dataframe[bait + f'_vs_{control_name}_ratios'].apply(pd.Series)
            replicate_cols = [f'R{i + 1}' for i in range(df_split.shape[1])]
            df_split.columns = replicate_cols
            df_EB_data = pd.concat([dataframe, df_split], axis=1)
            df_EB_data.loc[:, ['Genes'] + replicate_cols].to_csv(tmp_save_path + bait +"_EB_data.csv", index=False)
            r_script_path = r_path
            input_filename = tmp_save_path + bait +"_EB_data.csv"
            subprocess.run(["Rscript", r_script_path, input_filename, tmp_save_path + bait +'_results.csv'],check=True)
            eb_result = pd.read_csv(tmp_save_path + bait +'_results.csv', usecols=['Genes','pvalue','FDR'])
            EB_data = EB_data.merge(eb_result.rename(columns={'pvalue': bait +'_p_value','FDR': bait + '_p_value_adjusted'}), on='Genes', how='outer').merge(df_EB_data.loc[:,['Genes',bait + f'_vs_{control_name}_log2FC', bait +f'_vs_{control_name}_min_log2FC']],on='Genes',how='outer')
        mapping_dict = {str(k).split('\\')[-1].split('.')[0]: v for k, v in column_dict.items()}
        report_data['Run'] = report_data['Run'].replace(mapping_dict)
        final = get_peptide_count(report_data,EB_data)
        savename = "_".join(sorted(baits_value)) + "_results.csv"
        final.to_csv(result_save_path + savename, index=False)
        files = glob.glob(os.path.join(tmp_save_path, '*'))
        for f in files:
            if os.path.isfile(f):
                os.remove(f)

    table = dash_table.DataTable(
        id='result_table',
        columns=[{"name": i, "id": i} for i in final.columns],
        data=final.to_dict('records'),
        page_size=10,
        style_table={'overflowX': 'auto'},
        filter_action="native",
        sort_action="native",
        sort_mode="multi"
    )
    fig = processed_volcano(baits_value[0],psm_cutoff,savename)
    options = [[i,i] for i in baits_value]
    return fig, table, dmc.RadioGroup(
            children=dmc.Group([dmc.Radio(l, value=k) for k, l in options], my=10),
            id="radiogroup-simple",
            value="",
            label="Select your Bait to show the results",
            size="md",
            mb=10,
        ), 'DONE!'

def show_results_cond_comp(contents,filename,n_clicks, median_filter, allow_nas,low_log2FC,low_adjpval,psm_cutoff,bait_name, normalization,baits,comparison_direction):
    if n_clicks is None:
        raise PreventUpdate
    baits_value = baits[0]['props']['value']
    comparison_index = comparison_direction['props']['children'][1]['props']['value']
    tmp_save_path = os.path.join(os.path.dirname(__file__), "tmp/")
    result_save_path = os.path.join(os.path.dirname(__file__), "Results/")
    filename_to_index = {name: index for index, name in enumerate(filename)}
    annotation_index = next(
        (i for i, val in enumerate(filename) if '.tsv' not in val),
        None 
    )
    annotation_data = checkbox_table(contents[annotation_index], filename[annotation_index])
    raw_data = checkbox_table(contents[filename_to_index['report.unique_genes_matrix.tsv']], filename[filename_to_index['report.unique_genes_matrix.tsv']])
    report_usecols = ['Genes', 'Run', 'Protein.Group']
    if 'report.tsv' in filename_to_index:
        report_data = checkbox_table(contents[filename_to_index['report.tsv']], filename[filename_to_index['report.tsv']], usecols=report_usecols)
    else:
        report_data = checkbox_table(contents[filename_to_index['report.parquet']], filename[filename_to_index['report.parquet']], usecols=report_usecols)
    if raw_data is None or annotation_data is None or report_data is None or annotation_data.empty or raw_data.empty or report_data.empty or len(baits_value) == 0:
        raise PreventUpdate
    else:
        column_dict = dict(zip(annotation_data.iloc[:,0], annotation_data.iloc[:,1]))
        data = raw_data.rename(columns=column_dict)
        control_name_list = data.columns[data.columns.isin(annotation_data[annotation_data['Control']==True]['Runs'].tolist())].tolist()
        control_name = control_name_list[0].split('_')[0]
        filtered_baits = [item for item in data.columns if any(bait in item for bait in baits_value)]
        selected_data = data.loc[:,['Genes'] + filtered_baits + control_name_list]
        if median_filter == 0:
            dataframe = get_final_data(selected_data,control_name_list,'OST',filter_on=False)
        else:
            dataframe = get_final_data(selected_data,control_name_list,'OST',median_filter_threshold = 4 - allow_nas, median_filter_cutoff = median_filter/100,allow_nas=allow_nas,filter_on=True)
        EB_data = dataframe.iloc[:,0:1]
        for bait in baits_value:
            df_split = dataframe[bait + f'_vs_{control_name}_ratios'].apply(pd.Series)
            replicate_cols = [f'R{i + 1}' for i in range(df_split.shape[1])]
            df_split.columns = replicate_cols
            df_EB_data = pd.concat([dataframe, df_split], axis=1)
            df_EB_data.loc[:, ['Genes'] + replicate_cols].to_csv(tmp_save_path + bait +"_EB_data.csv", index=False)
            r_script_path = r_path
            input_filename = tmp_save_path + bait +"_EB_data.csv"
            subprocess.run(["Rscript", r_script_path, input_filename, tmp_save_path + bait +'_results.csv'], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            eb_result = pd.read_csv(tmp_save_path + bait +'_results.csv', usecols=['Genes','pvalue','FDR'])
            EB_data = EB_data.merge(eb_result.rename(columns={'pvalue': bait +'_p_value','FDR': bait + '_p_value_adjusted'}),on='Genes', how='outer').merge(df_EB_data.loc[:,['Genes',bait + f'_vs_{control_name}_log2FC', bait +f'_vs_{control_name}_min_log2FC']],on='Genes',how='outer')
        mapping_dict = {str(key).split('\\')[-1].split('.')[0]: value
        for key, value in column_dict.items()}
        report_data['Run'] = report_data['Run'].replace(mapping_dict)
        final_baits = get_peptide_count(report_data,EB_data)
        
        bait1 = baits_value[0]
        bait2 = baits_value[1]
        
        bait1_low_interactors = filter_peptide(final_baits[(final_baits[bait1 + '_p_value_adjusted'] < low_adjpval) & (final_baits[bait1 +f'_vs_{control_name}_log2FC'] > low_log2FC)], [],
                                [f'{control_name}_count', f'{bait1}_count'], f'{bait1}_count', 0, 0,filter_all=True,white_list=[bait_name])['Genes'].tolist()
        bait2_low_interactors = filter_peptide(final_baits[(final_baits[bait2 + '_p_value_adjusted'] < low_adjpval) & (final_baits[bait2 +f'_vs_{control_name}_log2FC'] > low_log2FC)], [],
                                [f'{control_name}_count', f'{bait2}_count'], f'{bait2}_count', 0, 0,filter_all=True,white_list=[bait_name])['Genes'].tolist()
        
        if comparison_index == 1:
            comparison = f'{bait1}_vs_{bait2}'
            final = condition_comparison(data, bait1, bait2, bait_name,bait1_low_interactors,bait2_low_interactors,
                                         report_data,tmp_save_path,r_path,fdr_correction=True,
                        home_path= os.path.join(os.path.dirname(__file__), "Results/"))
            final.dropna().to_csv(result_save_path + f'{bait1}_vs_{bait2}_results.csv', index=False)
        else:
            comparison = f'{bait2}_vs_{bait1}'
            final = condition_comparison(data, bait2, bait1, bait_name,bait1_low_interactors,bait2_low_interactors,
                                         report_data,tmp_save_path,r_path,fdr_correction=True,
                        home_path= os.path.join(os.path.dirname(__file__), "Results/"))
            final.dropna().to_csv(result_save_path + f'{bait2}_vs_{bait1}_results.csv', index=False)
        files = glob.glob(os.path.join(tmp_save_path, '*'))
        for f in files:
            if os.path.isfile(f):
                os.remove(f)

    table = dash_table.DataTable(
        id='result_table',
        columns=[{"name": i, "id": i} for i in final.dropna().columns],
        data=final.dropna().to_dict('records'),
        page_size=10,
        style_table={'overflowX': 'auto'},
        filter_action="native",
        sort_action="native",
        sort_mode="multi"
    )
    fig = None
    fig = processed_volcano_cond(bait_name,comparison,condition='Filtered Data')
    options = [[i,i] for i in ['Filtered Data','Full Data']]
    return fig, table, dmc.RadioGroup(
            children=dmc.Group([dmc.Radio(l, value=k) for k, l in options], my=10),
            id="radiogroup-simple",
            value="Filtered Data",
            label="Select your Bait to show the results",
            size="md",
            mb=10,
        ), 'DONE!'

#############################################################################################################################################################################################

def find_KRT_RPL_RPS(strings):
    pattern = r'^(RPL\d|KRT\d|RPS\d)|(?<=(RPL|KRT|RPS))\d[A-Z]$|(?<=(RPL|KRT|RPS))[A-Z]\d$'
    return [s for s in strings if re.match(pattern, s)]

def calculate_peptide_diff(row,bait,column_names,peptide_threshold,ratio_threshold, keep_list=[]):
    df = row[column_names].to_dict()
    max_value = max(df.values())
    original = df.copy()
    if row['Genes'] in keep_list:
        return True
    elif df[bait] == max_value:
        if bait in original:
            df.pop(bait)
            key = max(df, key=df.get)
            if original[bait]!=0 and original[bait] - df[key] >= peptide_threshold:
                if (original[bait] - df[key]) / original[bait] >= ratio_threshold:
                    return True
                else:
                    return False
            else:
                return False
        else:
            return False
    else:
        return False

# Filter the data that the peptide count pass the threshold for 1) highest, 2) count differnce, 3) ratio
# data: the dataframe you want to filter
# column_names: all peptide counts column names
# bait: the bait name in string type (e.g. : 'BIN1_Count')
# peptide_threshold,ratio_threshold: cutoff for count differnce and ratio
# Return a dataframe that removed the proteins
def filter_peptide(data,filter_gene_list,column_names,bait,peptide_threshold,ratio_threshold,filter_all = False, lower_bound =[0.01,2], white_list=[]):
    df = data.copy()
    df['Keep'] = True
    filtered_genes_data = df[df['Genes'].isin(filter_gene_list + find_KRT_RPL_RPS(df['Genes'].tolist()))]
    bait_name = bait.split('_')[0]
    if filter_all == False:
        low_confidence = df[(df[bait_name + '_p_value_adjusted'] > lower_bound[0]) | (df[bait_name + '_vs_control_log2FC'] < lower_bound[1])]
        filter_data = pd.concat([filtered_genes_data,low_confidence])
        filter_data = filter_data.drop_duplicates(subset=['Genes'])
    else:
        filter_data = df.copy()
    if not filter_data.empty:
        filter_data['Keep'] = filter_data.apply(lambda row: calculate_peptide_diff(row,bait,column_names,peptide_threshold,ratio_threshold,keep_list=white_list),axis=1)
        df = df[~df['Genes'].isin(filter_gene_list + find_KRT_RPL_RPS(df['Genes'].tolist()) + filter_data['Genes'].tolist())]
        if not filter_data.empty:
            filter_data = filter_data[filter_data['Keep'] == True].reset_index().drop(columns='index')
            return pd.concat([df,filter_data])
        else:
            return df
def median_filter(row,column_names,df,bait,threshold = 3,cutoff = 0.5):
    values = []
    if cutoff == 0 or row['Genes'] == bait:
        return row
    else:
        for column in column_names:
            intensity_list = sorted(df[column].dropna().tolist(),reverse=True)
            cutoff_index = int(len(intensity_list)*cutoff)
            cutoff_value = intensity_list[cutoff_index]
            if row[column] < cutoff_value:
                value = np.nan
            else:
                value = row[column]
            values.append(value)
        if np.sum(~np.isnan(values)) < threshold:
            row[column_names] = values 
    return row

# Get the bait name from a list
def get_bait(elements):
    baits = set()
    for element in elements:
        baits.add(element.split('_')[0])
    return list(baits)

def calculate_t_control(row,bait_name,control_name,colnames,data,min_dict,scaling_factors,method = 'DFH',allow_nas=1):
    df = data.copy()
    values = {}
    ratios = []
    p_value = None
    MED_log2FC = None
    MIN_log2FC = None
    t_score = None
    bait_colnames = list(filter(lambda x: str(bait_name)+'_R' in x, colnames))
    control_colnames = list(filter(lambda x: str(control_name)+'_R' in x, colnames))
    control_min = min_dict
    bait_Nas = str(bait_name)+'_Nas'
    control_Nas = str(control_name)+'_Nas'
    bait = {key.split('_')[1]: value for key, value in df.loc[row.name,bait_colnames].to_dict().items() if not math.isnan(value)}
    control = {key.split('_')[1]: value for key, value in df.loc[row.name,control_colnames].to_dict().items() if not math.isnan(value)}
    if row[bait_Nas]<=allow_nas:
        if row[control_Nas]<=allow_nas:
            values = {f"{bait_name}_{key}:{control_name}_{key}": (bait[key], control[key]) for key in bait if key in control}
            for item in values.items():
                ratios.append(np.log2((item[1][0]/item[1][1])/scaling_factors[item[0]]))
            if len(ratios) <= 2:
                for bait_item in {key: value for key, value in bait.items() if key not in control}.items():
                    for control_item in {key: value for key, value in control.items() if key not in bait}.items():
                        ratios.append(np.log2((bait_item[1]/control_item[1])/scaling_factors[f"{bait_name}_{bait_item[0]}:{control_name}_{control_item[0]}"]))
        elif row[control_Nas] != 4 and row[control_Nas] > allow_nas:
            values = {f"{bait_name}_{key}:{control_name}_{key}": (bait[key], control[key]) for key in bait if key in control}
            for item in values.items():
                ratios.append(np.log2((item[1][0]/item[1][1])/scaling_factors[item[0]]))
            for bait_item in {key: value for key, value in bait.items() if key not in control}.items():
                tem_ratios =[]
                for control_item in {key: value for key, value in control.items() if key in bait}.items():
                    tem_ratios.append(np.log2((bait_item[1]/control_item[1])/scaling_factors[f"{bait_name}_{bait_item[0]}:{control_name}_{control_item[0]}"]))
                if len(tem_ratios) > 0:
                    ratios.append(np.mean(tem_ratios))
                else:
                    tem_ratios =[]
                    for bait_item in {key: value for key, value in bait.items() if key not in control}.items():
                        for control_item in {key: value for key, value in control.items() if key not in bait}.items():
                            tem_ratios.append(np.log2((bait_item[1]/control_item[1])/scaling_factors[f"{bait_name}_{bait_item[0]}:{control_name}_{control_item[0]}"]))
                    ratios = tem_ratios
        elif row[control_Nas] == 4:
            control_imp = control_min
            values = {f"{bait_name}_{key}:{control_name}_{key}": (bait[key], control_imp[key]) for key in bait if key in control_imp}
            for item in values.items():
                ratios.append(np.log2((item[1][0]/item[1][1])/scaling_factors[item[0]]))
    else:
        pass
    if len(ratios) > 0:
        t_score = np.divide(np.nanmean(ratios) * np.sqrt(4-row[bait_Nas]), np.nanstd(ratios, dtype='float64', ddof=1))
        if method == 'DFH':
            df = 7 - row[bait_Nas] if row[control_Nas] == 4 else 7 - row[bait_Nas] - row[control_Nas]
            if df > 0:
                    p_value = t.sf(abs(t_score), df)
            else:
                pass
        else:
            df = 3 if len(ratios) == 4 else 2
            if t_score is not None and df is not None:
                if df > 0:
                    p_value = t.sf(abs(t_score), df)
                else:
                    pass
        MED_log2FC = np.nanmedian(ratios) if len(ratios) > 0 else None
        MIN_log2FC = np.nanmin(ratios) if len(ratios) > 0 else None
    else:
        t_score, p_value, MED_log2FC, MIN_log2FC = None, None, None, None
    return t_score, p_value, MED_log2FC, MIN_log2FC, ratios

def calculate_t_dynamic(row,bait_name,control_name,colnames,data,scaling_factors,allow_nas=1):
    df = data.copy()
    ratios = []
    values = {}
    p_value = None
    MED_log2FC = None
    MIN_log2FC = None
    t_score = None
    bait_colnames = list(filter(lambda x: str(bait_name)+'_R' in x, colnames))
    control_colnames = list(filter(lambda x: str(control_name)+'_R' in x, colnames))
    bait_min = df.loc[:,bait_colnames].min().to_dict()
    bait_min = {key.split('_')[1]: value for key, value in bait_min.items()}
    control_min = df.loc[:,control_colnames].min().to_dict()
    control_min = {key.split('_')[1]: value for key, value in control_min.items()}
    bait_Nas = str(bait_name)+'_Nas'
    control_Nas = str(control_name)+'_Nas'
    bait = {key.split('_')[1]: value for key, value in df.loc[row.name,bait_colnames].to_dict().items() if not math.isnan(value)}
    control = {key.split('_')[1]: value for key, value in df.loc[row.name,control_colnames].to_dict().items() if not math.isnan(value)}
    if row[bait_Nas]<=allow_nas:
        values = {f"{bait_name}_{key}:{control_name}_{key}": (bait[key], control[key]) for key in bait if key in control}
        if row[control_Nas]<=allow_nas:
            for item in values.items():
                ratios.append(np.log2((item[1][0]/item[1][1])/scaling_factors[item[0]]))
            if len(ratios) <= 2:
                for bait_item in {key: value for key, value in bait.items() if key not in control}.items():
                    for control_item in {key: value for key, value in control.items() if key not in bait}.items():
                        ratios.append(np.log2((bait_item[1]/control_item[1])/scaling_factors[f"{bait_name}_{bait_item[0]}:{control_name}_{control_item[0]}"]))
        else:
            control_imp = control_min
            values = {f"{bait_name}_{key}:{control_name}_{key}": (bait[key], control_imp[key]) for key in bait if key in control_imp}
            for item in values.items():
                ratios.append(np.log2((item[1][0]/item[1][1])/scaling_factors[item[0]]))
    elif row[control_Nas]<=allow_nas:
            bait_imp = bait_min
            values = {f"{bait_name}_{key}:{control_name}_{key}": (bait_imp[key], control[key]) for key in control if key in bait_imp}
            for item in values.items():
                ratios.append(np.log2((item[1][0]/item[1][1])/scaling_factors[item[0]]))
    else:
        pass
    if len(ratios) > 0:
        t_score = np.divide(np.nanmean(ratios) * np.sqrt(4-row[bait_Nas]), np.nanstd(ratios, dtype='float64', ddof=1))
        df = 4 if len(ratios) == 3 else 6 if len(ratios) == 4 else None
        if t_score is not None and df is not None:
            p_value = t.sf(abs(t_score), df)
        MED_log2FC = np.median(ratios) if len(ratios) > 0 else None
        MIN_log2FC = np.min(ratios) if len(ratios) > 0 else None
    else:
        t_score, p_value, MED_log2FC, MIN_log2FC = None, None, None, None
    return t_score, p_value, MED_log2FC, MIN_log2FC, ratios


def find_scaling_factor(df,bait_name, control_name):
    data = df.copy()
    cond1_columns = [col for col in data.columns if bait_name in col]
    cond2_columns = [col for col in data.columns if control_name in col]
    for cond1 in cond1_columns:
        for cond2 in cond2_columns:
            ratio_column_name = f"{cond1}:{cond2}"
            data[ratio_column_name] = data[cond1] / data[cond2]
    scaling_factors = data.loc[:,data.columns[data.columns.str.contains(':')].tolist()].median().to_dict()
    return scaling_factors
def get_final_data(data,control_name_list,stats_method,median_filter_threshold = 3,median_filter_cutoff = 0.5,allow_nas = 1,filter_on=False):
    df = data.copy()
    control_name = control_name_list[0].split('_')[0]
    baits = get_bait(df.columns[~df.columns.isin(['Genes','Protein'] + control_name_list)].to_list())
    baits_Nas = [elem + '_Nas' for elem in baits]
    baits_vs_control_t_score = [elem + '_vs_' + control_name +'_t_score' for elem in baits]
    baits_p_value = [elem + '_p_value' for elem in baits]
    baits_vs_control_log2FC = [elem + '_vs_'+ control_name +'_log2FC' for elem in baits]
    baits_vs_control_min_log2FC = [elem + '_vs_'+ control_name +'_min_log2FC' for elem in baits]
    baits_vs_control_ratios = [elem + '_vs_'+ control_name +'_ratios' for elem in baits]
    df[control_name + '_Nas'] = df[df.columns[df.columns.str.contains(control_name)].tolist()].isna().sum(axis=1)
    for i in range(len(baits)):
        scaling_factors = find_scaling_factor(data,baits[i],control_name)
        column_names = df.columns[df.columns.str.contains(baits[i])].tolist()
        min_dict = df.loc[:,df.columns[df.columns.str.contains(control_name)].to_list()].min().to_dict()
        min_dict = {key.split('_')[1]: value for key, value in min_dict.items()}
        if filter_on == True:
            df = df.apply(lambda row: median_filter(row,column_names,df,baits[i],threshold=median_filter_threshold,cutoff=median_filter_cutoff), axis=1)
        else:
            pass
        df[baits_Nas[i]] = df[df.columns[df.columns.str.contains(baits[i])].tolist()].isna().sum(axis=1)
        df[[baits_vs_control_t_score[i],baits_p_value[i],
            baits_vs_control_log2FC[i],baits_vs_control_min_log2FC[i],
            baits_vs_control_ratios[i]]] = df.apply(lambda row: calculate_t_control(row,baits[i],control_name,df.columns[df.columns.str.contains(str(baits[i])+'|' + control_name)].tolist(),
                                                                                        df,min_dict,scaling_factors=scaling_factors, method =stats_method, allow_nas = allow_nas), 
                                                                                        axis=1,result_type='expand')
    return df

def get_bait_row(row):
    return row['Run'].split('_')[0]

def get_peptide_count(df,data):
    df['Bait'] = df.apply(lambda row: get_bait_row(row), axis= 1)
    row_count = df.groupby(['Genes','Bait']).size().reset_index(name='count')
    baits = list(set(df['Bait']))
    for i in range(len(baits)):
        data = data.merge(row_count[row_count['Bait'] == baits[i]].iloc[:,[0,2]].rename(columns={'count': str(baits[i]) + '_count'}), on='Genes', how = 'left')
        data[baits[i] + '_count'] = data[baits[i] + '_count'].fillna(0)
        data[baits[i] + '_count'] = data[baits[i] + '_count'].astype(int)
    result = data.merge(df.loc[:,['Protein.Group','Genes']].drop_duplicates(['Genes']), how='left',on='Genes')
    return result

def update_volcano(savename,bait, pvalue_type, pval_cutoff, foldchange_cutoff, precursor_cutoff,protein_name, uniprot_id, label_list=','):
    result_save_path = os.path.join(os.path.dirname(__file__), "Results/")
    data = pd.read_csv(result_save_path + savename)
    font_size = 15
    pval_cutoff = float(pval_cutoff)
    foldchange_cutoff = float(foldchange_cutoff)
    precursor_cutoff = int(precursor_cutoff)
    label_list = [item.strip() for item in label_list.split(',')]
    if len(label_list) == 1 and label_list[0] == '':
        label_list = []
    label_proteins = data[(data['Genes'].isin(protein_name)) | (data['Protein.Group'].isin(uniprot_id)) | (data['Genes'].isin(label_list)) | (data['Protein.Group'].isin(label_list))]
    # Early exit if no data / no pval column
    if data.empty or f"{bait}_p_value" not in data.columns:
        return go.Figure()

    # Keep only relevant columns and apply precursor/Genes filter
    data = data[data.columns[data.columns.str.contains(str(bait) + "|Genes|Protein|_count")]]
    data = data[(data[f"{bait}_count"] >= precursor_cutoff) | (data["Genes"] == bait)]

    # Identify key columns
    log2_columns = str(data.columns[(~data.columns.str.contains("_min_log2FC")) &
                                    (data.columns.str.contains("_log2FC"))][0])
    min_log2_columns = str(data.columns[data.columns.str.contains("_min_log2FC")][0])
    adjpval_columns = str(data.columns[data.columns.str.contains("adjusted")][0])
    rawpval_columns = str(data.columns[(~data.columns.str.contains("adjusted")) &
                                       (data.columns.str.contains("p_value"))][0])
    protein_columns = str(data.columns[data.columns.str.contains("Genes")][0])

    # Add formatted string columns
    for new_col, src in [
        ("MED_log2FC", log2_columns),
        ("MIN_log2FC", min_log2_columns),
        ("RAW_pval", rawpval_columns),
        ("Adjpval", adjpval_columns),
    ]:
        data[new_col] = data[src].round(4).astype(str)

    # Build PSMs_str tooltip column
    pepcounts = data.columns[data.columns.str.contains("PepCount|count|PSM")]
    data["PSMs_str"] = data[pepcounts].apply(
        lambda row: "<br>".join(
            [f"{col}: {val}" for col, val in row.items() if pd.notnull(val)]
        ),
        axis=1,
    )

    # Choose which p-value column to use
    if pvalue_type == "adjpval":
        y_col = adjpval_columns
        y_title = "-log10(Adj P-value)"
    else:
        y_col = rawpval_columns
        y_title = "-log10(Raw P-value)"

    # Split into up / down / non-significant
    downregulated_df = data[
        (data[y_col] < pval_cutoff)
        & (data[log2_columns] <= -foldchange_cutoff)
        & (data[log2_columns] < 0)
    ]
    upregulated_df = data[
        (data[y_col] < pval_cutoff)
        & (data[log2_columns] >= foldchange_cutoff)
        & (data[log2_columns] > 0)
    ]
    non_df = data[
        ~data[protein_columns].isin(
            downregulated_df[protein_columns].tolist()
            + upregulated_df[protein_columns].tolist()
        )
    ]

    # Helper for hover text
    def tooltip(df):
        return (
            "Protein: " + df[protein_columns] + "<br>"
            "MED log2FC: " + df["MED_log2FC"] + "<br>"
            "MIN log2FC: " + df["MIN_log2FC"] + "<br>"
            "RAW pval:" + df["RAW_pval"] + "<br>"
            "Adjpval:" + df["Adjpval"] + "<br>"
            + df["PSMs_str"]
        )

    fig = go.Figure()
    x_lim = max(abs(data[log2_columns]))

    # Layout
    fig.update_layout(
        xaxis=dict(
            range=[-x_lim - 0.5, x_lim + 0.5],
            title="Log2FC",
            title_font=dict(size=font_size),
            tickfont=dict(size=font_size),
        ),
        yaxis=dict(
            title=y_title,
            title_font=dict(size=font_size),
            tickfont=dict(size=font_size),
        ),
        showlegend=False,
    )

    # Down, non-sig, up
    fig.add_trace(
        go.Scatter(
            x=downregulated_df[log2_columns],
            y=-np.log10(downregulated_df[y_col]),
            mode="markers",
            marker=dict(color="blue"),
            text=tooltip(downregulated_df),
            name="Down-regulated",
        )
    )
    fig.add_trace(
        go.Scatter(
            x=non_df[log2_columns],
            y=-np.log10(non_df[y_col]),
            mode="markers",
            marker=dict(color="grey"),
            text=tooltip(non_df),
            name="Non-significant",
        )
    )
    fig.add_trace(
        go.Scatter(
            x=upregulated_df[log2_columns],
            y=-np.log10(upregulated_df[y_col]),
            mode="markers",
            marker=dict(color="red"),
            text=tooltip(upregulated_df),
            name="Up-regulated",
        )
    )

    # Threshold lines
    fig.add_vline(x=foldchange_cutoff, line_width=3, line_dash="dash", line_color="green")
    fig.add_vline(x=-foldchange_cutoff, line_width=3, line_dash="dash", line_color="green")
    fig.add_hline(y=-np.log10(pval_cutoff), line_width=1.5, line_dash="dash", line_color="green")
    fig.add_hline(
        y=-np.log10(pval_cutoff * 0.1), line_width=1.5, line_dash="dash", line_color="green"
    )

    # Highlight bait if present
    for _, row in label_proteins.iterrows():
        fig.add_annotation(
            x=row[log2_columns],
            y=-1 * np.log10(row[y_col])+0.1,
            text=row['Genes'],
            showarrow=False,
            arrowhead=2,
            font=dict(color='green',size=font_size)
            )

    fig.write_html(os.path.join(result_save_path, f"{bait}_modified.html"))
    upregulated_df.to_csv(os.path.join(result_save_path, f"{bait}_network.csv"), index=False)
    return fig
        

def processed_volcano(bait,psm_cutoff,savename):
    font_size = 15
    fig = go.Figure()
    result_save_path = os.path.join(os.path.dirname(__file__), "Results/")
    data = pd.read_csv(result_save_path + savename)
    if data.empty:
        pass
    elif bait +'_p_value' not in data.columns:
        pass
    else:
        data = data[data.columns[data.columns.str.contains(str(bait) + '|Genes|Protein|_count')]]
        data = data[(data[str(bait) + '_count'] >= psm_cutoff) | (data['Genes'] == bait)]
        log2_columns = str(data.columns[(~data.columns.str.contains('_min_log2FC')) & 
                                    (data.columns.str.contains('_log2FC'))][0])
        min_log2_columns = str(data.columns[data.columns.str.contains('_min_log2FC')][0])
        adjpval_columns = str(data.columns[data.columns.str.contains('adjusted')][0])
        rawpval_columns = str(data.columns[(~data.columns.str.contains('adjusted')) & 
                                    (data.columns.str.contains('p_value'))][0])
        protein_columns = str(data.columns[data.columns.str.contains('Genes')][0])
        numeric_cols = data.select_dtypes(include='number').columns
        data[numeric_cols] = data[numeric_cols].fillna(1)
        data[protein_columns] = data[protein_columns].map(str)
        data['MED_log2FC'] = data[log2_columns].round(4).map(str)
        data['MIN_log2FC'] = data[min_log2_columns].round(4).map(str)
        data['RAW_pval'] = data[rawpval_columns].round(4).map(str)
        data['Adjpval'] = data[adjpval_columns].round(4).map(str)
        pepcounts = data.columns[data.columns.str.contains('PepCount|count|PSM')]
        data['PSMs_str'] = data[pepcounts].apply(
            lambda row: '<br>'.join([f"{col}: {val}" for col, val in row.items() if pd.notnull(val)]),
            axis=1)
        downregulated_df = data[(data[adjpval_columns] < 0.05) & (data[log2_columns] <= -1) & (data[log2_columns] < 0)]
        upregulated_df = data[(data[adjpval_columns] < 0.05) & (data[log2_columns] >= 1) & (data[log2_columns] > 0)] 
        non_df = data[~data[protein_columns].isin(downregulated_df[protein_columns].tolist() + upregulated_df[protein_columns].tolist())]
        fig.add_trace(go.Scatter(
        x=downregulated_df[log2_columns],
        y=-1 * np.log10(downregulated_df[adjpval_columns]),
        mode='markers',
        marker=dict(color='blue'),
        text= 
        'Protein: ' + downregulated_df[protein_columns] + '<br>' +
        'MED log2FC: ' + downregulated_df['MED_log2FC'] + '<br>' +
        'MIN log2FC: ' + downregulated_df['MIN_log2FC'] + '<br>' +
        'RAW pval:' + downregulated_df['RAW_pval'] + '<br>' +
        'Adjpval:' + downregulated_df['Adjpval'] + '<br>' +
        downregulated_df['PSMs_str'],
        name='Down-regulated'
        ))
        fig.add_trace(go.Scatter(
        x=non_df[log2_columns],
        y=-1 * np.log10(non_df[adjpval_columns]),
        mode='markers',
        marker=dict(color='grey'),
        text= 
        'Protein: ' + non_df[protein_columns]+ '<br>' +
        'MED log2FC: ' + non_df['MED_log2FC'] + '<br>' +
        'MIN log2FC: ' + non_df['MIN_log2FC'] + '<br>' +
        'RAW pval:' + non_df['RAW_pval'] + '<br>' +
        'Adjpval:' + non_df['Adjpval'] + '<br>' +
        non_df['PSMs_str'],
        name='Non-significant'
        ))
        fig.add_trace(go.Scatter(
        x=upregulated_df[log2_columns],
        y=-1 * np.log10(upregulated_df[adjpval_columns]),
        mode='markers',
        marker=dict(color='red'),
        text= 
        'Protein: ' + upregulated_df[protein_columns]+ '<br>' +
        'MED log2FC: ' + upregulated_df['MED_log2FC'] + '<br>' +
        'MIN log2FC: ' + upregulated_df['MIN_log2FC'] + '<br>' +
        'RAW pval:' + upregulated_df['RAW_pval'] + '<br>' +
        'Adjpval:' + upregulated_df['Adjpval'] + '<br>' +
        upregulated_df['PSMs_str'],
        name='Up-regulated'
        ))
        x_lim = max(abs(data[log2_columns]))
        fig.add_vline(x=1, line_width=3, line_dash="dash", line_color="green")
        fig.add_vline(x=-1, line_width=3, line_dash="dash", line_color="green")
        fig.add_hline(y=1, line_width=1.5, line_dash="dash", line_color="green")
        fig.add_hline(y=2, line_width=1.5, line_dash="dash", line_color="green")
        fig.update_layout(
                        xaxis=dict(range=[-x_lim - 0.5, x_lim + 0.5], title="Log2FC", title_font=dict(size=font_size),tickfont=dict(size=font_size)),
                        yaxis=dict(title="-log10(P-value)", title_font=dict(size=font_size),tickfont=dict(size=font_size)),
                        showlegend=False)
        if str(bait) not in data[protein_columns].tolist():
            pass
        else:
            fig.add_annotation(
                x=data[data[protein_columns] == str(bait)][log2_columns].iloc[0],
                y=-1 * np.log10(data[data[protein_columns] == str(bait)][adjpval_columns].iloc[0]) + 0.3,
                text=data[data[protein_columns] == str(bait)][protein_columns].iloc[0],
                showarrow=False,
                font=dict(color='green',size = font_size)
            )
        fig.write_html(result_save_path + f'{bait}.html')
        return fig

def processed_volcano_cond(bait,comparison,condition):
    font_size = 15
    fig = go.Figure()
    result_save_path = os.path.join(os.path.dirname(__file__), "Results/")
    if condition == 'Full Data':
        data = pd.read_csv(result_save_path + f'{comparison}_results.csv')
    else:
        data = pd.read_csv(result_save_path + f'{comparison}_filtered_results.csv')
    if data.empty:
        pass
    else:
        log2_columns = str(data.columns[(~data.columns.str.contains('_MIN_log2FC')) & 
                                    (data.columns.str.contains('_log2FC'))][0])
        MIN_log2_columns = str(data.columns[data.columns.str.contains('_MIN_log2FC')][0])
        adjpval_columns = str(data.columns[data.columns.str.contains('adjusted')][0])
        rawpval_columns = str(data.columns[(~data.columns.str.contains('adjusted')) & 
                                    (data.columns.str.contains('p_value'))][0])
        protein_columns = str(data.columns[data.columns.str.contains('Genes')][0])
        numeric_cols = data.select_dtypes(include='number').columns
        data[numeric_cols] = data[numeric_cols].fillna(1)
        data[protein_columns] = data[protein_columns].map(str)
        data['MED_log2FC'] = data[log2_columns].round(4).map(str)
        data['MIN_log2FC'] = data[MIN_log2_columns].round(4).map(str)
        data['RAW_pval'] = data[rawpval_columns].round(4).map(str)
        data['Adjpval'] = data[adjpval_columns].round(4).map(str)
        pepcounts = data.columns[data.columns.str.contains('PepCount|count|PSM')]
        data['PSMs_str'] = data[pepcounts].apply(
            lambda row: '<br>'.join([f"{col}: {val}" for col, val in row.items() if pd.notnull(val)]),
            axis=1)
        downregulated_df = data[(data[adjpval_columns] < 0.05) & (data[log2_columns] <= -1) & (data[log2_columns] < 0)]
        upregulated_df = data[(data[adjpval_columns] < 0.05) & (data[log2_columns] >= 1) & (data[log2_columns] > 0)] 
        non_df = data[~data[protein_columns].isin(downregulated_df[protein_columns].tolist() + upregulated_df[protein_columns].tolist())]
        fig.add_trace(go.Scatter(
        x=downregulated_df[log2_columns],
        y=-1 * np.log10(downregulated_df[adjpval_columns]),
        mode='markers',
        marker=dict(color='blue'),
        text= 
        'Protein: ' + downregulated_df[protein_columns] + '<br>' +
        'MED log2FC: ' + downregulated_df['MED_log2FC'] + '<br>' +
        'MIN log2FC: ' + downregulated_df['MIN_log2FC'] + '<br>' +
        'RAW pval:' + downregulated_df['RAW_pval'] + '<br>' +
        'Adjpval:' + downregulated_df['Adjpval'] + '<br>' +
        downregulated_df['PSMs_str'],
        name='Down-regulated'
        ))
        fig.add_trace(go.Scatter(
        x=non_df[log2_columns],
        y=-1 * np.log10(non_df[adjpval_columns]),
        mode='markers',
        marker=dict(color='grey'),
        text= 
        'Protein: ' + non_df[protein_columns]+ '<br>' +
        'MED log2FC: ' + non_df['MED_log2FC'] + '<br>' +
        'MIN log2FC: ' + non_df['MIN_log2FC'] + '<br>' +
        'RAW pval:' + non_df['RAW_pval'] + '<br>' +
        'Adjpval:' + non_df['Adjpval'] + '<br>' +
        non_df['PSMs_str'],
        name='Non-significant'
        ))
        fig.add_trace(go.Scatter(
        x=upregulated_df[log2_columns],
        y=-1 * np.log10(upregulated_df[adjpval_columns]),
        mode='markers',
        marker=dict(color='red'),
        text= 
        'Protein: ' + upregulated_df[protein_columns]+ '<br>' +
        'MED log2FC: ' + upregulated_df['MED_log2FC'] + '<br>' +
        'MIN log2FC: ' + upregulated_df['MIN_log2FC'] + '<br>' +
        'RAW pval:' + upregulated_df['RAW_pval'] + '<br>' +
        'Adjpval:' + upregulated_df['Adjpval'] + '<br>' +
        upregulated_df['PSMs_str'],
        name='Up-regulated'
        ))
        x_lim = max(abs(data[log2_columns]))
        fig.add_vline(x=1, line_width=3, line_dash="dash", line_color="green")
        fig.add_vline(x=-1, line_width=3, line_dash="dash", line_color="green")
        fig.add_hline(y=1, line_width=1.5, line_dash="dash", line_color="green")
        fig.add_hline(y=2, line_width=1.5, line_dash="dash", line_color="green")
        fig.update_layout(
                        xaxis=dict(range=[-x_lim - 0.5, x_lim + 0.5], title="Log2FC", title_font=dict(size=font_size),tickfont=dict(size=font_size)),
                        yaxis=dict(title="-log10(P-value)", title_font=dict(size=font_size),tickfont=dict(size=font_size)),
                        showlegend=False)
        if str(bait) not in data[protein_columns].tolist():
            pass
        else:
            fig.add_annotation(
                x=data[data[protein_columns] == str(bait)][log2_columns].iloc[0],
                y=-1 * np.log10(data[data[protein_columns] == str(bait)][adjpval_columns].iloc[0]) + 0.3,
                text=data[data[protein_columns] == str(bait)][protein_columns].iloc[0],
                showarrow=False,
                font=dict(color='green',size = font_size)
            )
        if condition == 'Full Data':
            fig.write_html(result_save_path + f'{comparison}_full.html')
        else:
            fig.write_html(result_save_path + f'{comparison}_filtered.html')
        return fig
def volcano(file_name, data, UniProt_ID,p_value_col_name,adj_p_value_col_name, log2fc_med_col_name, log2fc_col_name, log2FC_threshold = 1, adjpval_threshold=0.05, font_size=15, show_title=False):
    fig = go.Figure()
    df = data.copy()
    df['Genes'] = df['Genes'].astype(str)
    df['adj_pval_str'] = round(df[adj_p_value_col_name],4).astype(str)
    df['med_log2FC_str'] = round(df[log2fc_med_col_name],4).astype(str)
    df['log2FC_str'] = round(df[log2fc_col_name],4).astype(str)
    df['pval_str'] = round(df[p_value_col_name],4).astype(str)
    pepcounts = df.columns[df.columns.str.contains('PepCount|count')]
    x_lim = max(abs(df[log2fc_med_col_name]))
    filtered = df[df['Genes'].isin(UniProt_ID)]
    df['PSMs_str'] = df[pepcounts].apply(
        lambda row: '<br>'.join([f"{col}: {val}" for col, val in row.items() if pd.notnull(val)]),
        axis=1)
    fig.add_trace(go.Scatter(
    x=df[(df[adj_p_value_col_name] <= adjpval_threshold) & (df[log2fc_med_col_name] <= -log2FC_threshold)][log2fc_med_col_name],
    y=-1 * np.log10(df[(df[adj_p_value_col_name] <= adjpval_threshold) & (df[log2fc_med_col_name] <= -log2FC_threshold)][adj_p_value_col_name]),
    mode='markers',
    marker=dict(color='blue'),
    text= 'Protein: ' + df[(df[adj_p_value_col_name] <= adjpval_threshold) & (df[log2fc_med_col_name] <= -log2FC_threshold)]['Genes'] + '<br>' +
    'MinLog2FC: ' + df[(df[adj_p_value_col_name] <= adjpval_threshold) & (df[log2fc_med_col_name] <= -log2FC_threshold)]['log2FC_str'] + '<br>' +
    'MedLog2FC: ' + df[(df[adj_p_value_col_name] <= adjpval_threshold) & (df[log2fc_med_col_name] <= -log2FC_threshold)]['med_log2FC_str'] + '<br>' +
    'p-value: ' + df[(df[adj_p_value_col_name] <= adjpval_threshold) & (df[log2fc_med_col_name] <= -log2FC_threshold)]['pval_str'] + '<br>' +
    'adj_p-value: ' + df[(df[adj_p_value_col_name] <= adjpval_threshold) & (df[log2fc_med_col_name] <= -log2FC_threshold)]['adj_pval_str'] + '<br>' +
    df[(df[adj_p_value_col_name] <= adjpval_threshold) & (df[log2fc_med_col_name] <= -log2FC_threshold)]['PSMs_str'],
    name='Down-regulated', 
    ))

    fig.add_trace(go.Scatter(
        x=df[(df[adj_p_value_col_name] > adjpval_threshold) | (abs(df[log2fc_med_col_name]) < log2FC_threshold)][log2fc_med_col_name],
        y=-1 * np.log10(df[(df[adj_p_value_col_name] > adjpval_threshold) | (abs(df[log2fc_med_col_name]) < log2FC_threshold)][adj_p_value_col_name]),
        mode='markers',
        marker=dict(color='grey'),
        text=        'Protein: ' + df[(df[adj_p_value_col_name] > adjpval_threshold) | (abs(df[log2fc_med_col_name]) < log2FC_threshold)]['Genes'] + '<br>' +
        'MinLog2FC: ' + df[(df[adj_p_value_col_name] > adjpval_threshold) | (abs(df[log2fc_med_col_name]) < log2FC_threshold)]['log2FC_str'] + '<br>' +
        'MedLog2FC: ' + df[(df[adj_p_value_col_name] > adjpval_threshold) | (abs(df[log2fc_med_col_name]) < log2FC_threshold)]['med_log2FC_str'] + '<br>' +
        'p-value: ' + df[(df[adj_p_value_col_name] > adjpval_threshold) | (abs(df[log2fc_med_col_name]) < log2FC_threshold)]['pval_str'] + '<br>' +
        'adj_p-value: ' + df[(df[adj_p_value_col_name] > adjpval_threshold) | (abs(df[log2fc_med_col_name]) < log2FC_threshold)]['adj_pval_str'] + '<br>' +
        df[(df[adj_p_value_col_name] > adjpval_threshold) | (abs(df[log2fc_med_col_name]) < log2FC_threshold)]['PSMs_str'],
    name='Non-significant',
    ))

    fig.add_trace(go.Scatter(
        x=df[(df[adj_p_value_col_name] <= adjpval_threshold) & (df[log2fc_med_col_name] >= log2FC_threshold)][log2fc_med_col_name],
        y=-1 * np.log10(df[(df[adj_p_value_col_name] <= adjpval_threshold) & (df[log2fc_med_col_name] >= log2FC_threshold)][adj_p_value_col_name]),
        mode='markers',
        marker=dict(color='red'),
        text= 'Protein: ' + df[(df[adj_p_value_col_name] <= adjpval_threshold) & (df[log2fc_med_col_name] >= log2FC_threshold)]['Genes'] + '<br>' +
        'MinLog2FC: ' + df[(df[adj_p_value_col_name] <= adjpval_threshold) & (df[log2fc_med_col_name] >= log2FC_threshold)]['log2FC_str'] + '<br>' +
        'MedLog2FC: ' + df[(df[adj_p_value_col_name] <= adjpval_threshold) & (df[log2fc_med_col_name] >= log2FC_threshold)]['med_log2FC_str'] + '<br>' +
        'p-value: ' + df[(df[adj_p_value_col_name] <= adjpval_threshold) & ((df[log2fc_med_col_name]) >= log2FC_threshold)]['pval_str'] + '<br>' +
        'adj_p-value: ' + df[(df[adj_p_value_col_name] <= adjpval_threshold) & ((df[log2fc_med_col_name]) >= log2FC_threshold)]['adj_pval_str'] + '<br>' +
        df[(df[adj_p_value_col_name] <= adjpval_threshold) & ((df[log2fc_med_col_name]) >= log2FC_threshold)]['PSMs_str'],
        name='Up-regulated',
    ))
    for _, row in filtered.iterrows():
        fig.add_annotation(
            x=row[log2fc_med_col_name],
            y=-1 * np.log10(row[adj_p_value_col_name])+0.1,
            text=row['Genes'],
            showarrow=False,
            arrowhead=2,
            font=dict(color='green',size=font_size)
            )
            # Customize the plot layout
    fig.add_vline(x=log2FC_threshold, line_width=3, line_dash="dash", line_color="green")
    fig.add_vline(x=-log2FC_threshold, line_width=3, line_dash="dash", line_color="green")
    fig.add_hline(y=-1*np.log10(adjpval_threshold), line_width=1.5, line_dash="dash", line_color="green")
    fig.add_hline(y=-1*np.log10(adjpval_threshold*0.1), line_width=1.5, line_dash="dash", line_color="green")
    fig.update_layout(
        xaxis=dict(range=[-x_lim - 0.5, x_lim + 0.5], title="Log2FC", title_font=dict(size=font_size),tickfont=dict(size=font_size)),
        yaxis=dict(title="-log10(Adj P-value)", title_font=dict(size=font_size),tickfont=dict(size=font_size)),
        showlegend=False)
    if show_title:
        fig.update_layout(xaxis=dict(zeroline=False),  # Remove x-axis zero line
        yaxis=dict(zeroline=False),
        title=f"{file_name} - Log2FC: {log2FC_threshold}; Adjusted P-value: {adjpval_threshold}")
    # Show the plot
    
    return fig.write_html(file_name + '.html')

def condition_comparison(df, bait1, bait2, bait_annotation,bait1_interactomes,bait2_interactomes,peptide_data,tmp_save_path,r_path,fdr_correction=True,
                         home_path= os.path.join(os.path.dirname(__file__), "Results/")):
    data = df[df.columns[df.columns.str.contains(f'{bait1}_R|{bait2}_R|Genes')]]
    data = data.rename(columns={f'{bait2}_R1': 'control_R1',
                                f'{bait2}_R2': 'control_R2',
                                f'{bait2}_R3': 'control_R3',
                                f'{bait2}_R4': 'control_R4'})
    baits = [bait1,'control']
    scaling_factors = {}
    cond1_columns = [col for col in data.columns if bait1 in col]
    cond2_columns = [col for col in data.columns if 'control' in col]
    for cond1 in cond1_columns:
        for cond2 in cond2_columns:
            ratio_column_name = f"{cond1}:{cond2}"
            scaling_factors[ratio_column_name] = 1
    row = data[data['Genes'] == bait_annotation].iloc[0]
    #data.iloc[:,1:] = np.log2(data.iloc[:,1:])
    for column in data.columns[1:]:
        data[column] = data[column]/row[column] * row['control_R1']
    min_dict = data.iloc[:,1:].min().to_dict()
    for bait in baits:
        column_names = data.columns[data.columns.str.contains(bait)].tolist()
    baits_Nas = [elem + '_Nas' for elem in baits]
    for i in range(len(baits)):
        data[baits_Nas[i]] = data[data.columns[data.columns.str.contains(baits[i])].tolist()].isna().sum(axis=1)
    data[[f'{bait1}_t_score',f'{bait1}_p_value',
        f'{bait1}_MED_log2FC',f'{bait1}_MIN_log2FC',
        'ratios']] = data.apply(lambda row: calculate_t_dynamic(row,f'{bait1}','control',
                                                                    [f'{bait1}_R1', f'{bait1}_R2',f'{bait1}_R3', f'{bait1}_R4',
                                                                    'control_R1', 'control_R2', 'control_R3','control_R4'],data,scaling_factors), axis=1,result_type='expand')
    df_split = data['ratios'].apply(pd.Series)
    replicate_cols = [f'R{i + 1}' for i in range(df_split.shape[1])]
    df_split.columns = replicate_cols
    df_EB_data = pd.concat([data, df_split], axis=1)
    df_EB_data.loc[:, ['Genes'] + replicate_cols].to_csv(f'{tmp_save_path}{bait1}vs{bait2}_data.csv', index=False)
    r_script_path = r_path
    input_filename = f'{tmp_save_path}{bait1}vs{bait2}_data.csv'
    subprocess.run(["Rscript", r_script_path, input_filename, f'{tmp_save_path}{bait1}vs{bait2}_EB_data.csv'], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    EB_data = pd.read_csv(f'{tmp_save_path}{bait1}vs{bait2}_EB_data.csv').loc[:,['Genes','pvalue','FDR']].rename(columns={'pvalue':f'{bait1}_p_value',
                                                                                                            'FDR':f'{bait1}_p_value_adjusted'})
    EB_data = EB_data.merge(df_EB_data.loc[:,['Genes',f'{bait1}_MED_log2FC', f'{bait1}_MIN_log2FC']],on='Genes',how='outer')
    final = get_peptide_count(peptide_data,EB_data)
    final_filtered = final[final['Genes'].isin([element for element in (bait1_interactomes + bait2_interactomes) if 'KRT' not in element])]
    if fdr_correction:
        final_filtered[f'{bait1}_p_value_adjusted'] = fdrcorrection(final_filtered[f'{bait1}_p_value'].to_numpy())[1]
        final_filtered.to_csv(home_path + f'{bait1}_vs_{bait2}_filtered_results.csv', index=False)
    else:
        pass
    return final