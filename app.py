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
import flask

app = Dash(__name__, 
           use_pages=True,
           external_stylesheets=[dbc.themes.BOOTSTRAP, dbc.icons.FONT_AWESOME],
           suppress_callback_exceptions=True)

app.layout = dmc.MantineProvider(
    children=[
        dash.page_container
    ]
)
if __name__ == "__main__":
    app.run(
        host="0.0.0.0",  # 👈 make it visible outside the container
        port=5065,
        debug=True
    )