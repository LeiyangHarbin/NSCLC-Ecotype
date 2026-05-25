# -*- coding: utf-8 -*-
"""
Created on Mon Jan 12 09:43:12 2026

@author: Li Honghao
"""

import os
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

path='D:/data/Ecotyper-lung/DiscoveryOutput'
cell_name=os.listdir(path)
del cell_name[4]
del cell_name[-3:]

my_color=[ '#ff0029','#ffea00','#00ff00','#00ecff','#2a00ff']

data=[]
for cell in cell_name:
    file_path=os.path.join(path, cell,'state_assignment.txt')
    df=pd.read_table(file_path)
    df['cell']=cell
    data.append(df)
    
data_plot = pd.concat(data, ignore_index=True)
data_plot['cell'] = data_plot['cell'].replace({'Monocytes.and.Macrophages': 'Mon/Mac'})

def prepare_percentage_data(df, cell_col='cell', state_col='State'):
    # 计算每个细胞类型中各个状态的计数
    cross_tab = pd.crosstab(df[cell_col], df[state_col])
    
    # 转换为百分比
    percentage_df = cross_tab.div(cross_tab.sum(axis=1), axis=0) * 100
    
    # 重置索引以便绘图
    percentage_df = percentage_df.reset_index()
    
    # 转换为长格式
    percentage_long = percentage_df.melt(id_vars=[cell_col], 
                                        value_vars=percentage_df.columns[1:],
                                        var_name=state_col,
                                        value_name='Percentage')
    
    return percentage_long, cross_tab

percentage_data, counts_data = prepare_percentage_data(data_plot)

# 确保状态按顺序排列
states = sorted(data_plot['State'].unique())
percentage_data['State'] = pd.Categorical(percentage_data['State'], categories=states, ordered=True)

# 确保细胞类型顺序（按原始顺序）
cell_order = data_plot['cell'].unique()
percentage_data['cell'] = pd.Categorical(percentage_data['cell'], categories=cell_order, ordered=True)

fig, ax = plt.subplots(figsize=(5, 10), dpi=300)
# 分组数据
grouped = percentage_data.groupby('cell')

# 获取每个细胞类型的累积高度
cell_types = percentage_data['cell'].cat.categories
num_cells = len(cell_types)

# 为每个状态创建堆叠条
bottom = np.zeros(num_cells)

# 按状态顺序绘制
for i, state in enumerate(states):
    # 获取当前状态在每个细胞类型中的百分比
    state_percentages = []
    for cell in cell_types:
        cell_data = percentage_data[(percentage_data['cell'] == cell) & 
                                   (percentage_data['State'] == state)]
        if not cell_data.empty:
            state_percentages.append(cell_data['Percentage'].values[0])
        else:
            state_percentages.append(0)
    
    # 绘制当前状态
    ax.barh(range(num_cells), state_percentages, left=bottom, 
            color=my_color[i % len(my_color)], 
            edgecolor='white', height=0.8, label=f'State {state}')
    
    # 更新底部位置
    bottom += np.array(state_percentages)
    
ax.set_yticks(range(num_cells))
ax.set_yticklabels(cell_types, fontsize=12, fontweight='bold')

ax.set_xlabel('Percent', fontsize=16, fontweight='bold')
ax.set_xlim(0, 100)
ax.set_xticks(np.arange(0, 101, 20))
ax.set_xticklabels([f'{int(x)}%' for x in np.arange(0, 101, 20)], 
                   fontsize=12, fontweight='bold')

# 添加图例
handles, labels = ax.get_legend_handles_labels()
labels=['S01','S02','S03','S04','S05']
ax.legend(handles, labels, title='State', fontsize=10, 
          title_fontsize=14, frameon=False, bbox_to_anchor=(1.05, 0.5), 
          loc='center left')

save_dir="D:/data/Ecotyper-lung/barplot"
save_path=os.path.join(save_dir, 'state_percent_in_cell.pdf')
plt.savefig(save_path, 
            #dpi=600,                    # 高分辨率
       bbox_inches='tight',        # 紧凑边界
       facecolor='white',          # 白色背景（避免透明）
       transparent=False,          # 不透明
       edgecolor='none')
plt.show()
    