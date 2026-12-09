from experiment_handler import Experiment
import sys
import gc
import datetime
import numpy as np
from utils import *
import pandas as pd


def confidate():
    confidate_syn();
    confidate_benchmark();

    
#Generate data for box-whisker plots
def confidate_syn():
    exp_gen  = Experiment([],'./res/synthetic.pkl',True)
    exp_syn = Experiment([],'./res/confidence_syn.pkl',False)
    res = boxplot_statistics(exp_gen.exp_list)
    exp_syn.exp_list = res
    print(res)
    exp_syn.save_state();
    
    q = "syn_confidence"
    res.to_csv("./res/tabs/"+q+".txt", sep='\t', index=True)
    
def confidate_benchmark():
    exp_qccd = Experiment([],'./res/qccd.pkl',True)
    exp_sim  = Experiment([],'./res/sim.pkl',True)
    exp_bech = Experiment([],'./res/confidence_bench.pkl',False)
    df_combined = pd.concat([exp_qccd.exp_list, exp_sim.exp_list], ignore_index=True)
    res = boxplot_statistics(df_combined)
    exp_bech.exp_list = res
    exp_bech.save_state()
    print(res)
    q = "benchmark_confidence"
    res.to_csv("./res/tabs/"+q+".txt", sep='\t', index=True)


confidate()
