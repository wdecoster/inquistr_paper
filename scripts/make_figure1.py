#!/usr/bin/env python3
"""Compose Figure 1 (A: runtime vs threads; B, C: tool comparison runtime) from the timing tables.

Usage: make_figure1.py <benchmarking/results.tsv> <tool_comparison/results.tsv> \
           <tool_comparison/medaka_results.tsv> <out_prefix>

Only the medaka tandem rows are taken from the medaka table, so all other values are those of the
main comparison. Writes <out_prefix>.html/.png/.svg.
"""
import sys

import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

threads_tsv, tools_tsv, medaka_tsv, prefix = sys.argv[1:5]

threads = pd.read_csv(threads_tsv, sep='\t')
threads['minutes'] = threads['elapsed_seconds'] / 60
tools = pd.read_csv(tools_tsv, sep='\t')
medaka = pd.read_csv(medaka_tsv, sep='\t')
medaka = medaka[medaka['tool'] == 'medaka tandem']
tools = pd.concat([tools, medaka[tools.columns]], ignore_index=True)
tools['minutes'] = tools['elapsed_seconds'] / 60

tech_colors = {'pacbio': 'purple', 'ont': 'blue'}
tech_names = {'pacbio': 'PacBio', 'ont': 'ONT'}
tool_colors = {
    'inquiSTR': '#1f77b4', 'TRGT': '#ff7f0e', 'inquiSTR+TRGT': '#d62728',
    'LongTR': '#2ca02c', 'medaka tandem': '#8c564b', 'inquiSTR+LongTR': '#9467bd',
}
panels = [
    ('pacbio', ['inquiSTR', 'TRGT', 'inquiSTR+TRGT']),
    ('ont', ['inquiSTR', 'LongTR', 'medaka tandem', 'inquiSTR+LongTR']),
]


def label(tool):
    return tool.replace('+', '<br>+').replace('medaka tandem', 'medaka<br>tandem')


fig = make_subplots(rows=1, cols=3, column_widths=[0.30, 0.28, 0.42], horizontal_spacing=0.1,
                    subplot_titles=['', 'PacBio', 'ONT'])

# A: runtime versus number of threads
mean = threads.groupby(['technology', 'threads'])['minutes'].mean().reset_index()
for tech in ['pacbio', 'ont']:
    d = threads[threads['technology'] == tech]
    m = mean[mean['technology'] == tech]
    fig.add_trace(go.Scatter(x=d['threads'], y=d['minutes'], mode='markers', showlegend=False,
                             marker=dict(color=tech_colors[tech], size=10, opacity=0.5)), row=1, col=1)
    fig.add_trace(go.Scatter(x=m['threads'], y=m['minutes'], mode='lines+markers',
                             name=tech_names[tech], line=dict(color=tech_colors[tech], width=4),
                             marker=dict(color=tech_colors[tech], size=11)), row=1, col=1)

# B, C: tool comparison
for col_i, (tech, order) in enumerate(panels, start=2):
    tdf = tools[tools['technology'] == tech]
    n = len(order)
    for j, tool in enumerate(order):
        d = tdf[tdf['tool'] == tool]
        mv = d['minutes'].mean()
        fig.add_trace(go.Bar(x=[j], y=[mv], marker_color=tool_colors[tool], opacity=0.8, width=0.75,
                             showlegend=False), row=1, col=col_i)
        fig.add_trace(go.Scatter(x=[j] * len(d), y=d['minutes'], mode='markers', showlegend=False,
                                 marker=dict(color=tool_colors[tool], size=10, opacity=0.6,
                                             line=dict(width=1, color='white'))), row=1, col=col_i)
        # mean label sits above the highest replicate so it never collides with the points
        fig.add_trace(go.Scatter(x=[j], y=[d['minutes'].max()], mode='text', text=[f'{mv:.1f}'],
                                 textposition='top center', textfont=dict(size=22),
                                 showlegend=False, cliponaxis=False), row=1, col=col_i)
    fig.update_xaxes(tickmode='array', tickvals=list(range(n)), ticktext=[label(t) for t in order],
                     tickfont_size=20, range=[-0.6, n - 0.4], showgrid=False, row=1, col=col_i)

axis = dict(showline=True, linewidth=2, linecolor='black')
fig.update_xaxes(title_text='Number of threads', title_font_size=24, tickfont_size=21, dtick=2,
                 showgrid=True, gridcolor='lightgray', row=1, col=1, **axis)
for c in (2, 3):
    fig.update_xaxes(row=1, col=c, **axis)
for c in (1, 2, 3):
    fig.update_yaxes(title_text='Run time (minutes)', title_font_size=24, tickfont_size=21,
                     showgrid=True, gridcolor='lightgray', zeroline=False, rangemode='tozero',
                     row=1, col=c, **axis)

fig.update_layout(plot_bgcolor='white', width=1650, height=640, font=dict(size=22),
                  margin=dict(t=90, b=130, l=110, r=20),
                  legend=dict(x=0.29, y=0.98, xanchor='right', yanchor='top', font=dict(size=23)))
for a in fig['layout']['annotations']:
    a['font'] = dict(size=27)

# panel letters last, so the restyling loop above does not overwrite their font
domains = [fig.layout.xaxis.domain[0], fig.layout.xaxis2.domain[0], fig.layout.xaxis3.domain[0]]
for letter, x in zip('ABC', domains):
    fig.add_annotation(text=f'<b>{letter}</b>', x=x - 0.055, y=1.12, xref='paper', yref='paper',
                       showarrow=False, font=dict(size=36), xanchor='left')

fig.write_html(f'{prefix}.html', config={'toImageButtonOptions': {
    'format': 'png', 'filename': 'figure1', 'scale': 3}})
fig.write_image(f'{prefix}.png', scale=3)
fig.write_image(f'{prefix}.svg')
print('wrote', prefix)
