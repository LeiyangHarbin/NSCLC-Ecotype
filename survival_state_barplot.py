# -*- coding: utf-8 -*-
"""
Created on Mon Jan 12 14:44:20 2026

@author: Li Honghao
"""

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from lifelines import CoxPHFitter
from lifelines.statistics import multivariate_logrank_test

path='D:/data/Ecotyper-lung/DiscoveryOutput'
output_path='D:/data/Ecotyper-lung/barplot'
cell_name=os.listdir(path)
del cell_name[4]
del cell_name[-3:]

sur_data=pd.read_table('D:/data/Ecotyper-lung/lung_cancer_gpl570_combat_intersect_EcoTyper_annotation.txt')

cox_results=[]

for cell in cell_name:
    print(cell)
    # 读取状态分配文件
    assignment_file = os.path.join(path, cell, "state_assignment.txt")
    group_df = pd.read_csv(assignment_file, sep='\t')
            
    # 读取状态丰度文件
    abundance_file = os.path.join(path, cell, "state_abundances.txt")
    score_df = pd.read_csv(abundance_file, sep='\t')
    
    
    # 转置丰度矩阵
    score_df = score_df.T
    score_df.index.name = 'ID'
    score_df=score_df.loc[group_df['ID']]
    
    os_cell=sur_data[sur_data['ID'].isin(group_df['ID'])].copy()
    os_cell=os_cell.set_index('ID')
    os_cell=os_cell.iloc[:,-2:]
    os_cell.columns=['times','status']
    os_cell['status']=os_cell['status'].map({'dead':1,'alive':0}).astype(int)
    os_cell['times']=os_cell['times'].str.replace('[>< ]', '', regex=True).astype(float)#去除非数字符号，并转化
    os_cell=pd.concat([os_cell,score_df],axis=1)#按列拼接
    
    #对每个状态进行cox回归分析
    for state in score_df.columns:
        median_val=os_cell[state].median()
        os_cell['group'] = (os_cell[state] > median_val).astype(int)
        #cox回归
        cph=CoxPHFitter()
        cox_data=os_cell[['times','status','group']].copy()
        cph.fit(cox_data,duration_col='times',event_col='status')
        
        # 提取结果
        summary = cph.summary
                   
        cox_results.append({
            'CELL': f"{cell}-{state}",
            'HR': summary.loc['group', 'exp(coef)'],
            'z': summary.loc['group', 'z'],
            'pvalue': summary.loc['group', 'p'],
            'lower': summary.loc['group', 'exp(coef) lower 95%'],
            'upper': summary.loc['group', 'exp(coef) upper 95%']
        })
    
cox_df=pd.DataFrame(cox_results)
cox_df.to_csv(os.path.join(output_path, "coxoutput.csv"), index=False)

plot_data=cox_df[['CELL','HR','pvalue']].copy()
plot_data['CELL'] = plot_data['CELL'].replace({'Monocytes.and.Macrophages': 'Mon/Mac'})
        
# 转换pvalue：如果HR>1则取负log10，否则取正log10
plot_data['log_pvalue'] = np.where(
    plot_data['HR'] > 1,
    -np.log10(plot_data['pvalue']),
    np.log10(plot_data['pvalue'])
)

plot_data = plot_data.sort_values('log_pvalue', ascending=False)        

# 创建图形
fig, ax = plt.subplots(figsize=(10, max(8, len(plot_data) * 0.2)))
    
# 创建渐变色
'''
cmap = plt.cm.colors.LinearSegmentedColormap.from_list(
    'custom', ['red', 'white', 'blue']
   )
'''
norm = TwoSlopeNorm(vmin=plot_data['log_pvalue'].min(), 
                    vcenter=0, 
                    vmax=plot_data['log_pvalue'].max())

colors = plt.cm.RdBu_r(norm(plot_data['log_pvalue']))
# 绘制条形图
bars = ax.barh(range(len(plot_data)), plot_data['log_pvalue'], 
               color=colors)
    
# 设置y轴
ax.set_yticks(range(len(plot_data)))
ax.set_yticklabels(plot_data['CELL'])
    
# 设置x轴标签
ax.set_xlabel('-log10(p-value)',fontsize=12, fontweight='bold')
 
# 添加垂直线
ax.axvline(x=0, color='black', linewidth=0.5)
    
# 设置x轴刻度，显示绝对值
def abs_format(x, pos):
        return f'{abs(x):.1f}'
    
ax.xaxis.set_major_formatter(plt.FuncFormatter(abs_format))
ax.set_yticks([])
    
# 添加标签到条形
for i, (bar, log_p) in enumerate(zip(bars, plot_data['log_pvalue'])):
        if log_p > 0:
            ax.text(-0.1, bar.get_y() + bar.get_height()/2, plot_data.iloc[i]['CELL'],
                   ha='right', va='center', fontsize=10, fontweight='bold')
        else:
            ax.text(0.1, bar.get_y() + bar.get_height()/2, plot_data.iloc[i]['CELL'],
                   ha='left', va='center', fontsize=10, fontweight='bold')

save_dir="D:/data/Ecotyper-lung/barplot"
save_path=os.path.join(save_dir, 'survival_state)barplot.pdf')
plt.savefig(save_path, 
            #dpi=600,                    # 高分辨率
       bbox_inches='tight',        # 紧凑边界
       facecolor='white',          # 白色背景（避免透明）
       transparent=False,          # 不透明
       edgecolor='none')            
plt.show()
