#system imports
import sys
import os
import pickle
import gc
import time

#experiment config handler
from experiment_handler import Experiment

#data loaders between synthetic and tuebingen pairs
from data_factory import DataFactory as df

#helper functions
from utils import *

#method and competititors go here
from methods import MIKAx,SLOPEx,SLOPPYx,HECIx,TOPICx,RECIx, RESITx,IGCIx,LINGAMx

#for reproducibility in certain scenarios
import numpy as np
np.random.seed(37)

from experiment_factory import ExperimentFactory

def main():
    #mech = sys.argv[1]
    mechs,noises,rcounts,file_count,fname,restarts = ExperimentFactory.restart_setup()
    exp_cols   = ['idx','restarts','mech','noise','samples','method','S_XY','S_YX','C_XY','C_YX','parent','xk','yk','time']
    experiment = Experiment(exp_cols,fname,preload=False)
    print("saving to ",fname)
        
    #define arguments for methods
    mika_args = {'hidden_dim':100_000, 'batch_size':256, 'epochs':200, 'plr':1e-3, 'tlr':1e-1, 'bic_weight':1.0, 'mae_error':False, 'verbose':False, 'init_fraction':0.3, 'tau':10.0, 'warmup_epochs':20, 'ramp_epochs':10, 'loss_mode':'bic_loglik', 'parameter_penalty':'blocks', 'n_restarts':3, 'base_seed':42, 'eval_every':2, 'num_workers':0, 'hard_eval':True, 'standardize_x':False}  


    #initialize the methods
    tot_experiments = len(mechs)* len(noises) * len(rcounts)*file_count *len(restarts)
    predata=True


    #run experiments
    for res_id in restarts:
        m_counter = 0
        mika_args['n_restarts']=res_id
        methods = [MIKAx(**mika_args)]
        for m in methods:
            corr = 0
            exp_counter=0
            m_counter+=1
            for mech in mechs:
                for noise in noises:
                    #print("mech: ",mech,", noise: ",noise)
                    if not predata:
                        dataset,fname = df.load_data(df.SYNTHETIC,mech=mech, pairs=file_count,samples=rcounts[-1],noise_coeff=noise) 
                    else:
                        dataset,fname = df.load_presaved(df.SYNTHETIC,mech=mech, pairs=file_count,samples=rcounts[-1],noise_coeff=noise)

                    for rcount in rcounts:
                        for idx in range(0,len(dataset)):
                            exp_counter+=1
                            gc.collect()
                            try:
                                data                   =  dataset[idx][0:rcount,:]
                                start                  = time.time()
                                sxy,syx,cxy,cyx,parent,xk,yk = m.run(data,mech,idx,noise)
                                corr                   = corr+1 if parent ==0 else corr
                                elapsed                = time.time() - start
                                exp_res                = [idx+1,res_id,mech,noise,rcount,m.name_,sxy,syx,cxy,cyx,parent,xk,yk,elapsed]
                                print(exp_counter,".",m_counter,"/",tot_experiments,", restarts: ",res_id,", mech: ",mech,", noise: ",noise,", samples: ",rcount,", Method: ",m.name_,', S_XY: ',sxy,', S_YX: ',syx,', C_XY: ',cxy,', C_YX: ',cyx,', parent: ',parent,', xk/yk: ',xk,'/',yk,', time: ',np.round(elapsed,2))
                                experiment.add(exp_res)
                                experiment.save_state()
                            except Exception as e:
                                print(exp_counter,".",m_counter,"/",tot_experiments,", ",fname,", Method: ",m.name_," failed")
                                print(e)
                            gc.collect()

            print(m.name_,": ",corr)
            print('----------')

        print("#############")
        
    
main();