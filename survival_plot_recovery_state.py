# -*- coding: utf-8 -*-
"""
Created on Thu Jan 15 20:43:35 2026

@author: Li Honghao
"""

import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from lifelines import KaplanMeierFitter, CoxPHFitter

surv_path='D:/data/Ecotyper-lung/Recovery/bulk'
path='D:/data/Ecotyper-lung/Recovery/RecoveryOutput'
dataset_select=['GSE68465','TCGA-LUAD','TCGA-LUSC','GSE41271']
output_path='D:/data/Ecotyper-lung/survival/survivalplot-recover'

cell_name=os.listdir(os.path.join(path, dataset_select[1]))
del cell_name[4]
print(cell_name)

colors=['#E41A1C','#377EB8','#4DAF4A','#FF7F00','#984EA3','#595959']
for data in dataset_select:
    file_path=os.path.join(surv_path, f'{data}_annotation.txt')
    surv_data=pd.read_table(file_path)
    
    surv_data=surv_data.set_index('ID')
    os_cell=surv_data[['overall.survival.month',
           'overall.survival.status']]
    os_cell.columns=['times','status']
    os_cell['status']=os_cell['status'].map({'dead':1,'alive':0})
    os_cell['times'] = os_cell['times'].replace('na', np.nan)
    os_cell=os_cell.dropna()
    os_cell['times']=os_cell['times'].astype(float)
    for cell in cell_name:
        print(cell)
        state_file=os.path.join(path,data,cell,'heatmap_top_ann.txt')
        state_data=pd.read_table(state_file)
        survival_data=pd.concat([os_cell,state_data],axis=1,join='inner')
        survival_data=survival_data[['times','status','State']]
        survival_data.columns=['times','status','States']
        state_number=survival_data['States'].nunique()
        if state_number>2:
            print(cell)
            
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
                    
                
                plt.title(f'{data} {cell} {state}', fontsize=14, fontweight='bold')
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
                save_path=os.path.join(output_path,data, f'{cell}_{state}.pdf')
                plt.savefig(save_path, 
                            dpi=300,                    # 高分辨率
                       bbox_inches='tight',        # 紧凑边界
                       facecolor='white',          # 白色背景（避免透明）
                       transparent=False,          # 不透明
                       edgecolor='none')            
                plt.show()
        else:
            pass