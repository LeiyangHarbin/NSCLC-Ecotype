# -*- coding: utf-8 -*-
"""
Created on Thu Jan 15 14:11:48 2026

@author: Li Honghao
"""

import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test
import matplotlib
from matplotlib import colors as mcolors
from scipy import stats

surv_path='D:/data/Ecotyper-lung/Recovery/bulk'
path='D:/data/Ecotyper-lung/Recovery/RecoveryOutput'
dataset_select=['GSE68465','TCGA-LUAD','TCGA-LUSC','GSE41271']
os.makedirs('D:/data/Ecotyper-lung/survival/survivalplot-recover')
for data in dataset_select:
    os.makedirs(f'D:/data/Ecotyper-lung/survival/survivalplot-recover/{data}')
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
    for i,cell in enumerate(cell_name):
        print(cell)
        state_file=os.path.join(path,data,cell,'heatmap_top_ann.txt')
        state_data=pd.read_table(state_file)
        survival_data=pd.concat([os_cell,state_data],axis=1,join='inner')
        survival_data=survival_data[['times','status','State']]
        survival_data.columns=['times','status','States']
                
        
        # 进行Cox比例风险回归分析
        cph = CoxPHFitter()
        cph_data = survival_data.copy()
        # 将分类变量转换为虚拟变量
        cph_data = pd.get_dummies(cph_data, columns=['States'], drop_first=True)
        cph.fit(cph_data, duration_col='times', event_col='status')
        cox_result=cph.log_likelihood_ratio_test()
        p_value = cox_result.p_value
        

        # 绘制生存曲线
        plt.figure(figsize=(10, 6))
        states=survival_data['States'].unique()
        colors_dict = {state: colors[i] for i, state in enumerate(states)}
        
        for state in states:
            kmf = KaplanMeierFitter()
            mask = survival_data['States'] == state
            kmf.fit(survival_data.loc[mask, 'times'], 
                           survival_data.loc[mask, 'status'],
                           label=f'{state}')
            kmf.plot_survival_function(ci_show=False, color=colors_dict[state])
        
        plt.title(f'{cell}', fontsize=14, fontweight='bold')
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
        save_path=os.path.join(output_path,data, f'survival_{cell}.pdf')
        plt.savefig(save_path, 
                    dpi=300,                    # 高分辨率
               bbox_inches='tight',        # 紧凑边界
               facecolor='white',          # 白色背景（避免透明）
               transparent=False,          # 不透明
               edgecolor='none')            
        plt.show()
   
#生态型生存
for data in dataset_select:
    ecotypes=['E1', 'E2','E3', 'E4', 'E5', 'E6']
    colors_dict = {ecotype: colors[i] for i, ecotype in enumerate(ecotypes)}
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
    
    ecotype_file=os.path.join(path,data,'Ecotypes/ecotype_assignment.txt')
    ecotype_data=pd.read_table(ecotype_file)
    survival_data=pd.concat([os_cell,ecotype_data],axis=1,join='inner')
    survival_data=survival_data[['times','status','Ecotype']]
    survival_data.columns=['times','status','Ecotype']
    
    
    # 进行Cox比例风险回归分析
    cph = CoxPHFitter()
    cph_data = survival_data.copy()
    # 将分类变量转换为虚拟变量
    cph_data = pd.get_dummies(cph_data, columns=['Ecotype'], drop_first=True)
    try:
        cph.fit(cph_data, duration_col='times', event_col='status')
    except:
        cph_data=cph_data.drop('Ecotype_E3',axis=1)
        cph.fit(cph_data, duration_col='times', event_col='status')
    cox_result=cph.log_likelihood_ratio_test()
    p_value = cox_result.p_value
    ecotypes=survival_data['Ecotype'].unique()
    ecotypes=sorted(ecotypes)



    # 绘制生存曲线
    plt.figure(figsize=(10, 6))
    

    for ecotype in ecotypes:
        kmf = KaplanMeierFitter()
        mask = survival_data['Ecotype'] == ecotype
        kmf.fit(survival_data.loc[mask, 'times'], 
                       survival_data.loc[mask, 'status'],
                       label=f'{ecotype}')
        kmf.plot_survival_function(ci_show=False, color=colors_dict[ecotype])

    plt.title(f'Ecotypes in {data}', fontsize=14, fontweight='bold')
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
    save_path=os.path.join(output_path,data, 'survival_Ecotype.pdf')
    plt.savefig(save_path, 
                dpi=300,                    # 高分辨率
           bbox_inches='tight',        # 紧凑边界
           facecolor='white',          # 白色背景（避免透明）
           transparent=False,          # 不透明
           edgecolor='none')            
    plt.show()
