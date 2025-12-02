import base64
import io
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import dash
from dash import dcc, html, Input, Output, State, dash_table
import plotly.express as px
from openai import OpenAI
import os

# setup OpenAI
client = OpenAI(api_key=os.environ.get("OPENAI_API_KEY"))

# differential expression calculation
def calculate_de(df, group_a_cols, group_b_cols, group_a_name, group_b_name, fdr_cut=0.05, lfc_cut=1.0):
    
    # standardize gene column name
    original_gene_col = df.columns[0]
    
    # we rename first column gene so the code always knows where to find the gene names
    df = df.rename(columns={original_gene_col: "gene"})
    
    df["gene"] = df["gene"].astype(str).str.strip()

    # reshape data 
    long_df = df.melt(
        id_vars="gene", 
        value_vars=group_a_cols + group_b_cols, 
        var_name="sample", # sample names
        value_name="count" # expression numbers 
    )
    
    # add a group column to know if it's Group A or B
    long_df["group"] = long_df["sample"].apply(
        lambda s: group_a_name if s in group_a_cols else group_b_name
    )
    # convert counts to log2
    long_df["log_expr"] = np.log2(long_df["count"] + 1)

    # running statistical test
    # get log2-transformed expression data for each group
    a_data = np.log2(df[group_a_cols].values + 1)
    b_data = np.log2(df[group_b_cols].values + 1)
    
    # calculate the average expression for each gene in each group
    mean_a = np.mean(a_data, axis=1)
    mean_b = np.mean(b_data, axis=1)
    # calculate Log2 Fold Change (LFC)
    log2fc = mean_b - mean_a
    
    # run the t-test for every gene
    t_stat, p_vals = stats.ttest_ind(b_data, a_data, axis=1, equal_var=False)
    
    de = pd.DataFrame({
        "gene": df["gene"], 
        "mean_a": mean_a,
        "mean_b": mean_b,
        "log2fc": log2fc,
        "pval": p_vals
    })
    
    de = de.dropna(subset=["pval"])

    # adjust P-values for multiple testing
    de["fdr"] = multipletests(de["pval"], method="fdr_bh")[1]

    # calculate -log10(FDR) for the volcano plot y-axis
    de["minus_log10_fdr"] = -np.log10(de["fdr"] + 1e-300)
    
    # check if gene is Upregulated, Downregulated, or not significant
    conditions = [
        (de["fdr"] < fdr_cut) & (de["log2fc"] > lfc_cut), # Significant AND LFC > 1
        (de["fdr"] < fdr_cut) & (de["log2fc"] < -lfc_cut) # Significant AND LFC < -1
    ]
    choices = ["Upregulated", "Downregulated"]
    # apply the rules to create a status column
    de["status"] = np.select(conditions, choices, default="Not Significant")

    # return DE results and data for plotting
    return de, long_df

# get a quick summary about a gene from gpt
def get_ai_summary(gene_name):
    if not client:
        return "Summary Unavailable: No OpenAI API Key provided in code."
    
    prompt = f"""
    Explain the biological function of the gene {gene_name} in simple terms. 
    Max 40 words.
    """
    try:
        response = client.chat.completions.create(
            model="gpt-3.5-turbo",
            messages=[{"role": "user", "content": prompt}],
            max_tokens=100,
            temperature=0.5
        )

        return response.choices[0].message.content.strip()
    except Exception as e:
        return f"Error: {str(e)}"


# app layout

app = dash.Dash(__name__, suppress_callback_exceptions=True)
app.title = "RNA-Seq Explorer"

# main layout structure
app.layout = html.Div(style={'fontFamily': 'Segoe UI, sans-serif', 'maxWidth': '1400px', 'margin': '0 auto', 'padding': '20px'}, children=[
    
    # title 
    html.Div(style={'textAlign': 'center', 'marginBottom': '20px'}, children=[
        html.H1("Differential Expression Explorer", style={'color': '#2c3e50', 'marginBottom':'5px'}),
        html.P("Analyze RNA-seq data to find significant gene changes.", style={'color': '#7f8c8d', 'marginTop':'0'})
    ]),

    # stores data
    dcc.Store(id='stored-raw-data'),
    dcc.Store(id='stored-de-results'),
    dcc.Store(id='stored-long-data'),

    # user interaction
    html.Div(style={'backgroundColor': '#f8f9fa', 'padding': '15px', 'borderRadius': '10px', 'border': '1px solid #ddd'}, children=[
        
        html.P("Note: The first column of your CSV should contain gene name", 
               style={'fontSize': '0.9em', 'color': '#e67e22', 'fontWeight': 'bold', 'marginBottom': '5px'}),

        # file upload area
        dcc.Upload(
            id='upload-data',
            children=html.Div(['Drag and Drop or Click to Select CSV File']),
            style={
                'width': '100%', 'height': '50px', 'lineHeight': '50px',
                'borderWidth': '2px', 'borderStyle': 'dashed', 'borderRadius': '5px',
                'textAlign': 'center', 'borderColor': '#3498db', 'cursor': 'pointer', 'backgroundColor': '#fff'
            },
            multiple=False
        ),
        # message about the upload status
        html.Div(id='upload-status', style={'marginTop': '10px', 'fontWeight': 'bold', 'color': 'green', 'textAlign': 'center'}),

        # group selection area 
        html.Div(id='group-selection-container', style={'display': 'none', 'marginTop': '20px'}, children=[
            html.Div(style={'display': 'flex', 'gap': '20px', 'justifyContent': 'center'}, children=[
                # Group A settings 
                html.Div(style={'width': '45%'}, children=[
                    html.Label("Group A (Control) Name:"),
                    dcc.Input(id="group-a-name", value="Control", type="text", style={'width': '100%'}),
                    dcc.Dropdown(id="group-a-cols", multi=True, placeholder="Select columns...") # Column selector
                ]),
                # Group B settings
                html.Div(style={'width': '45%'}, children=[
                    html.Label("Group B (Condition) Name:"),
                    dcc.Input(id="group-b-name", value="Treatment", type="text", style={'width': '100%'}),
                    dcc.Dropdown(id="group-b-cols", multi=True, placeholder="Select columns...") # Column selector
                ])
            ]),
            
            # start analysis button
            html.Div(style={'textAlign': 'center', 'marginTop': '20px'}, children=[
                html.Button("Run Analysis", id="run-btn", n_clicks=0, 
                            style={'backgroundColor': '#2ecc71', 'color': 'white', 'padding': '10px 30px', 'border': 'none', 'borderRadius': '5px', 'cursor': 'pointer', 'fontSize': '16px'}),
            ])
        ])
    ]),

    # results
    html.Div(id='results-container', style={'display': 'none', 'marginTop': '20px'}, children=[
        # tabs 
        dcc.Tabs(colors={"border": "#dcdcdc", "primary": "#3498db", "background": "#f9f9f9"}, children=[
            
            # tab 1: plots
            dcc.Tab(label='Analysis Dashboard', children=[
                html.Div(style={'display': 'flex', 'flexWrap': 'wrap', 'gap': '20px', 'marginTop': '20px'}, children=[
                    
                    # Left: Volcano Plot for all genes
                    html.Div(style={'flex': '3', 'minWidth': '500px'}, children=[
                        html.Div(style={'border': '1px solid #ccc', 'borderRadius': '5px', 'padding': '10px', 'backgroundColor': 'white'}, children=[
                             dcc.Graph(id="volcano-plot", style={'height': '60vh'}) 
                        ])
                    ]),

                    # Right: Gene Inspector when a dot is clicked
                    html.Div(style={'flex': '2', 'minWidth': '350px'}, children=[
                        html.Div(style={'border': '1px solid #ccc', 'borderRadius': '5px', 'padding': '15px', 'backgroundColor': 'white', 'height': '60vh', 'overflowY': 'auto'}, children=[
                            html.H3("Gene Inspector", style={'marginTop': '0', 'textAlign': 'center'}),
                            html.P("Click a dot on the left to view details.", id="inspector-hint", style={'textAlign': 'center', 'color': '#777'}),
                            
                            dcc.Loading(children=[
                                # Violin plot of selected gene
                                dcc.Graph(id="gene-violin", style={'height': '300px', 'display': 'none'}), 
                            
                                html.Div(id="gene-stats-card")
                            ])
                        ])
                    ])
                ])
            ]),

            # tab 2: lists of up/downregulated genes
            dcc.Tab(label='Gene Lists (Up/Down)', children=[
                html.Div(style={'padding': '20px', 'backgroundColor': 'white', 'border': '1px solid #ccc', 'marginTop': '20px'}, children=[
                    html.Div(style={'display': 'flex', 'gap': '40px'}, children=[
                        # table for Upregulated genes
                        html.Div(style={'flex': 1}, children=[
                            html.H4("Top Upregulated Genes", style={'color': '#e74c3c'}),
                            dash_table.DataTable(id='up-table', page_size=15, style_table={'overflowX': 'auto'}, sort_action="native")
                        ]),
                        # table for Downregulated genes
                        html.Div(style={'flex': 1}, children=[
                            html.H4("Top Downregulated Genes", style={'color': '#3498db'}),
                            dash_table.DataTable(id='down-table', page_size=15, style_table={'overflowX': 'auto'}, sort_action="native")
                        ])
                    ])
                ])
            ])
        ])
    ])
])

# callbacks

# handles file upload, saves data, and prepares group selection dropdowns
@app.callback(
    Output('stored-raw-data', 'data'),
    Output('upload-status', 'children'),
    Output('group-selection-container', 'style'),
    Output('group-a-cols', 'options'),
    Output('group-b-cols', 'options'),
    Input('upload-data', 'contents'),
    prevent_initial_call=True
)
def handle_data_io(contents):
    if contents:
        # decode uploaded file data
        content_type, content_string = contents.split(',')
        decoded = base64.b64decode(content_string)
        try:
            df = pd.read_csv(io.StringIO(decoded.decode('utf-8')))
            
            # get all column names except the first one
            cols = df.columns.tolist()
            sample_cols = cols[1:]
            
            # store the data
            return df.to_dict('records'), f"Loaded {len(df)} rows successfully!", {'display': 'block'}, sample_cols, sample_cols
        except Exception as e:
            return None, f"Error: {e}", {'display': 'none'}, [], []
    
    return None, "", {'display': 'none'}, [], []

# 'Run Analysis' button is clicked
@app.callback(
    Output('stored-de-results', 'data'),
    Output('stored-long-data', 'data'),
    Output('results-container', 'style'),
    Input('run-btn', 'n_clicks'),
    State('stored-raw-data', 'data'),
    State('group-a-cols', 'value'),
    State('group-b-cols', 'value'),
    State('group-a-name', 'value'),
    State('group-b-name', 'value'),
    prevent_initial_call=True
)
def run_analysis(n_clicks, raw_data, a_cols, b_cols, a_name, b_name):
    # only run if button was clicked and groups were selected
    if n_clicks == 0 or not raw_data or not a_cols or not b_cols:
        return dash.no_update, dash.no_update, {'display': 'none'}

    # convert stored data back to DataFrame and call the main calculation function
    df = pd.DataFrame(raw_data)
    de_results, long_df = calculate_de(df, a_cols, b_cols, a_name, b_name)
    # store the results and show the results
    return de_results.to_dict('records'), long_df.to_dict('records'), {'display': 'block'}

# render Volcano Plot and Up/Down tables
@app.callback(
    Output('volcano-plot', 'figure'),
    Output('up-table', 'data'),
    Output('down-table', 'data'),
    Input('stored-de-results', 'data'),
    State('group-a-name', 'value'),
    State('group-b-name', 'value')
)
def render_main_views(de_data, a_name, b_name):
    if not de_data:
        return {}, [], []
    
    df = pd.DataFrame(de_data)
    
    # create the scatter plot where X is LFC and Y is significance (-log10 FDR)
    fig = px.scatter(
        df,
        x="log2fc",
        y="minus_log10_fdr",
        color="status", # color dots based on upregulated, downregulated, or not significant
        color_discrete_map={
            "Upregulated": "#e74c3c", # Red
            "Downregulated": "#3498db", # Blue
            "Not Significant": "#bdc3c7" # Grey
        },
        hover_name="gene",
        custom_data=["gene"], # lets us know which gene was clicked
        title=f"Volcano Plot: {b_name} vs {a_name}",
        hover_data={}, 
        labels={"log2fc": f"Effect Size (>0: Expressed more in {b_name}, <0: Expressed more in {a_name}", "minus_log10_fdr": "Confidence (-log10 FDR): >0.62 Statistically Significant"}
    )

    fig.update_traces(
    hovertemplate=(
        "Gene: %{customdata[0]}<br>" +
        "Effect size (log2FC): %{x:.2f}<br>" +
        "Statistical Significance (-log10(FDR)): %{y:.2f}<extra></extra>"
    )
)
    
    # find the boundary for significant genes
    max_y = df["minus_log10_fdr"].max() * 1.1
    min_x = df["log2fc"].min() * 1.1
    max_x = df["log2fc"].max() * 1.1
    sig_y = -np.log10(0.05)
    
    # add a red box for Upregulated genes (LFC > 1 and Significant)
    fig.add_shape(type="rect", x0=1, y0=sig_y, x1=max_x, y1=max_y,
        fillcolor="red", opacity=0.1, line_width=0, layer="below")
    
    # add a blue box for Downregulated genes (LFC < -1 and Significant)
    fig.add_shape(type="rect", x0=-1, y0=sig_y, x1=min_x, y1=max_y,
        fillcolor="blue", opacity=0.1, line_width=0, layer="below")

    fig.update_layout(
        template="simple_white", 
        clickmode='event+select', # allows clicking dots
        margin=dict(l=40, r=40, t=40, b=40),
        legend=dict(orientation="h", yanchor="bottom", y=1.02, xanchor="right", x=1)
    )

    # prepare data for the gene list tables
    cols = ['gene', 'log2fc', 'fdr', 'mean_a', 'mean_b']
    # get top 50 Upregulated and Downregulated genes sorted by significance
    up = df[df['status'] == "Upregulated"].sort_values('fdr').head(50)
    down = df[df['status'] == "Downregulated"].sort_values('fdr').head(50)
    
    # format nicely
    for d in [up, down]:
        for c in ['log2fc', 'mean_a', 'mean_b']: d[c] = d[c].round(2)
        d['fdr'] = d['fdr'].apply(lambda x: f'{x:.2e}')

    return fig, up[cols].to_dict('records'), down[cols].to_dict('records')

# updates Gene Inspector panel when a user clicks a dot on the volcano plot
@app.callback(
    Output('gene-violin', 'figure'),
    Output('gene-violin', 'style'),
    Output('gene-stats-card', 'children'),
    Output('inspector-hint', 'style'),
    Input('volcano-plot', 'clickData'),
    State('stored-de-results', 'data'),
    State('stored-long-data', 'data')
)
def update_gene_inspector(clickData, de_data, long_data):

    if not clickData or not de_data or not long_data:
        return {}, {'display': 'none'}, "", {'display': 'block'}

    try:
        # get the gene name from the clicked dot
        gene_name = clickData['points'][0]['customdata'][0]
    except:
        return {}, {'display': 'none'}, "Error selecting gene", {'display': 'block'}
    
    de_df = pd.DataFrame(de_data)
    long_df = pd.DataFrame(long_data)
    
    # find  stats for the selected gene
    row = de_df[de_df['gene'] == gene_name].iloc[0]
    # find all the individual expression data points for the selected gene
    sub = long_df[long_df['gene'] == gene_name]

    # create a violin plot to show expression data distribution per group
    fig = px.violin(
        sub, x="group", y="log_expr", color="group", 
        box=True, points="all", 
        title=f"{gene_name} Expression",
        color_discrete_sequence=px.colors.qualitative.Bold
    )
    fig.update_layout(
        template="simple_white", 
        showlegend=False,
        margin=dict(l=30, r=30, t=40, b=30)
    )

    # get AI summary for the gene
    ai_text = get_ai_summary(gene_name)
    
    # create information card for gene
    card = html.Div([
        html.H4(f"Selected Gene: {gene_name}", style={'borderBottom': '2px solid #3498db', 'paddingBottom':'5px'}),
        
        html.Div(style={'backgroundColor': '#e8f6f3', 'padding': '10px', 'borderRadius': '5px', 'marginBottom': '10px'}, children=[
            html.Strong("Gene Description:"),
            html.P(ai_text, style={'fontStyle': 'italic', 'margin': '5px 0 0 0', 'fontSize': '0.9em'})
        ]),

        html.Table(style={'width': '100%', 'fontSize': '0.95em'}, children=[
            html.Tr([html.Td(html.B("Fold Change:")), html.Td(f"{row['log2fc']:.2f}")]),
            html.Tr([html.Td(html.B("P-value:")), html.Td(f"{row['pval']:.2e}")]),
            html.Tr([html.Td(html.B("Significance:")), html.Td(f"{row['status']}", style={'color': 'red' if 'Up' in row['status'] else 'blue'})]),
        ])
    ])

    return fig, {'display': 'block', 'height': '300px'}, card, {'display': 'none'}

if __name__ == "__main__":
    app.run(port=8001, debug=True)