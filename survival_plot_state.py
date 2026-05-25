# -*- coding: utf-8 -*-
"""
Created on Thu Jan 15 19:41:40 2026

@author: Li Honghao
"""

import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from lifelines import KaplanMeierFitter, CoxPHFitter

path='D:/data/Ecotyper-lung/DiscoveryOutput'
output_path='D:/data/Ecotyper-lung/survival/survivalplot'
cell_name=os.listdir(path)
del cell_name[4]
del cell_name[-3:]

colors=['#E41A1C','#377EB8','#4DAF4A','#FF7F00','#984EA3','#595959']

for cell in cell_name:
    state_file=os.path.join(path,cell,'heatmap_top_ann.txt')
    state_data=pd.read_table(state_file)
    state_number=state_data['State'].nunique()
    if state_number>2:
        print(cell)
        survival_data=state_data[['overall.survival.month',
               'overall.survival.status', 'State']]
        survival_data.columns=['times','status','States']
        survival_data['status']=survival_data['status'].map({'dead':1,'alive':0}).astype(int)
        try:
            survival_data['times']=survival_data['times'].astype(float)
        except:
            survival_data['times']=survival_data['times'].str.replace('[>< ]', '', regex=True).astype(float)#去除非数字符号，并转化
        states=survival_data['States'].unique()
        states=sorted(states)
        for state in states:
            survivalplot_data=survival_data.copy()
            survivalplot_data['States']=np.where(survivalplot_data['States']==state, f'{state}','other states')
            
            # 进行Cox比例风险回归分析
            cph = CoxPHFitter()
            cph_data = survivalplot_data.copy()
            # 将分类变量转换为虚拟变量
            cph_data = pd.get_dummies(cph_data, columns=['States'], drop_first=True)
            cph.fit(cph_data, duration_col='times', event_col='status')
            cox_result=cph.log_likelihood_ratio_test()
            p_value = cox_result.p_value
            
            # 绘制生存曲线
            plt.figure(figsize=(10, 6))
            #绘制选择的state
            kmf = KaplanMeierFitter()
            mask = survivalplot_data['States'] == state
            kmf.fit(survivalplot_data.loc[mask, 'times'], 
                           survivalplot_data.loc[mask, 'status'],
                           label=f'{cell} {state}')
            kmf.plot_survival_function(ci_show=False, color=colors[0])
            #绘制other
            kmf = KaplanMeierFitter()
            mask = survivalplot_data['States'] == 'other states'
            kmf.fit(survivalplot_data.loc[mask, 'times'], 
                           survivalplot_data.loc[mask, 'status'],
                           label='other states')
            kmf.plot_survival_function(ci_show=False, color=colors[1])
                
            
            plt.title(f'{cell} {state}', fontsize=14, fontweight='bold')
            plt.xlabel('Months', fontsize=12)
            plt.ylabel('Survival probability', fontsize=12)
            plt.axhline(y=0.5, color='gray', linestyle='--', alpha=0.5)
            plt.ylim(-0.05, 1.05)
            p_text = f'P = {p_value:.3e}' if p_value < 0.001 else f'P = {p_value:.3f}'
            plt.text(0.7, 0.25, p_text, 
                     #transform=plt.transAxes,
                     fontsize=12, fontweight='bold',
                     bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
            #plt.grid(True, alpha=0.3)
            save_path=os.path.join(output_path, f'{cell}_{state}.pdf')
            plt.savefig(save_path, 
                        dpi=300,                    # 高分辨率
                   bbox_inches='tight',        # 紧凑边界
                   facecolor='white',          # 白色背景（避免透明）
                   transparent=False,          # 不透明
                   edgecolor='none')            
            plt.show()
    else:
        pass

    