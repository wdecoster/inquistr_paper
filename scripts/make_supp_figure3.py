#!/usr/bin/env python3
"""Supplementary Figure 3: peak memory of the tool comparison (PacBio and ONT panels).

Usage: make_supp_figure3.py <tool_comparison/results.tsv> <tool_comparison/medaka_results.tsv> <out_prefix>

Only the medaka tandem rows are taken from the medaka table. Writes <out_prefix>.html/.png/.svg.
"""
import sys

import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

tools_tsv, medaka_tsv, prefix = sys.argv[1:4]

df = pd.read_csv(tools_tsv, sep='\t')
medaka = pd.read_csv(medaka_tsv, sep='\t')
medaka = medaka[medaka['tool'] == 'medaka tandem']
df = pd.concat([df, medaka[df.columns]], ignore_index=True)

colors = {
    'inquiSTR': '#1f77b4', 'TRGT': '#ff7f0e', 'inquiSTR+TRGT': '#d62728',
    'LongTR': '#2ca02c', 'medaka tandem': '#8c564b', 'inquiSTR+LongTR': '#9467bd',
}
panels = [
    ('PacBio', 'pacbio', ['inquiSTR', 'TRGT', 'inquiSTR+TRGT']),
    ('ONT', 'ont', ['inquiSTR', 'LongTR', 'medaka tandem', 'inquiSTR+LongTR']),
]


def label(tool):
    return tool.replace('+', '<br>+').replace('medaka tandem', 'medaka<br>tandem')


fig = make_subplots(rows=1, cols=2, column_widths=[0.43, 0.57], horizontal_spacing=0.1,
                    subplot_titles=[p[0] for p in panels])
for col_i, (_, tech, order) in enumerate(panels, start=1):
    tdf = df[df['technology'] == tech]
    for j, tool in enumerate(order):
        d = tdf[tdf['tool'] == tool]
        mv = d['max_memory_gb'].mean()
        fig.add_trace(go.Bar(x=[j], y=[mv], marker_color=colors[tool], opacity=0.8, width=0.75,
                             showlegend=False), row=1, col=col_i)
        fig.add_trace(go.Scatter(x=[j] * len(d), y=d['max_memory_gb'], mode='markers',
                                 showlegend=False,
                                 marker=dict(color=colors[tool], size=8, opacity=0.6,
                                             line=dict(width=1, color='white'))), row=1, col=col_i)
        fig.add_trace(go.Scatter(x=[j], y=[d['max_memory_gb'].max()], mode='text',
                                 text=[f'{mv:.1f}'], textposition='top center',
                                 textfont=dict(size=15), showlegend=False, cliponaxis=False),
                      row=1, col=col_i)
    fig.update_xaxes(tickmode='array', tickvals=list(range(len(order))),
                     ticktext=[label(t) for t in order], tickfont_size=14,
                     range=[-0.6, len(order) - 0.4], showgrid=False, showline=True,
                     linewidth=2, linecolor='black', row=1, col=col_i)
    fig.update_yaxes(title_text='Maximum memory usage (GB)', title_font_size=17, tickfont_size=15,
                     showgrid=True, gridcolor='lightgray', zeroline=False, rangemode='tozero',
                     showline=True, linewidth=2, linecolor='black', row=1, col=col_i)

fig.update_layout(plot_bgcolor='white', width=1100, height=520, font=dict(size=16),
                  margin=dict(t=70, b=90, l=80, r=20))
for a in fig['layout']['annotations']:
    a['font'] = dict(size=19)

fig.write_html(f'{prefix}.html', config={'toImageButtonOptions': {
    'format': 'png', 'filename': 'supp_figure3', 'scale': 3}})
fig.write_image(f'{prefix}.png', scale=3)
fig.write_image(f'{prefix}.svg')
print('wrote', prefix)
