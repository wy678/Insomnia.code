# -*- coding: utf-8 -*-
"""
Created on Thu Oct 13 08:35:34 2022

@author: 123
"""

import pandas as pd
from tidepy.pred import TIDE
import os
os.chdir('E:/work/250324_sleep/18_tide')

df=pd.read_csv("data/3clusters_exprs_immu_log_normalize.tsv",sep="\t")
import math
df1=df-df.mean()
result1=TIDE(df1, cancer='Other',pretreat=True,vthres=0.)
result1.to_csv('result/brca_train_tide_immu.tsv',sep="\t")


df2=pd.read_csv("data/3clusters_exprs_immuno_log_normalize.tsv",sep="\t")
import math
df3=df2-df2.mean()
result2=TIDE(df3, cancer='Other',pretreat=False,vthres=0.)
result2.to_csv('result/brca_train_tide_immuno.tsv',sep="\t")

result = pd.concat([result1, result2], axis=0, ignore_index=False)
result.to_csv('result/brca_train_tide.tsv',sep="\t")


# [WARN] 5.21 % Genes are missing after converting to Entrez ID
# [WARN] 5.21 % Genes are missing after converting to Entrez ID