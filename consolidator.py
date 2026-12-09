from experiment_handler import Experiment
import sys
import gc
import datetime
import numpy as np
from utils import *
import pandas as pd


#Step 1: Load the desired pickle file after running your desired experiments by updating the fname variable.
#Step 2: Uncomment the query related to the experiment you ran.
#Step 3: Run the code to view the summarized results for that experiment.
def consolidate(fname,q):
    #fname = sys.argv[1]# './res/tot_res_1000.pkl'
    experiment = Experiment([],fname,True)
    benchmark_exp_cols   = ['idx','folder','samples','method','S_XY','S_YX','C_XY','C_YX','parent','time']
    synthetic_exp_cols   = ['idx','mech','noise','samples','method','S_XY','S_YX','C_XY','C_YX','parent','time']
    real_exp_cols   = ['idx','method','S_XY','S_YX','C_XY','C_YX','parent','time']
    fixed_k_cols   = ['idx','mech','noise','samples','method','S_XY','S_YX','C_XY','C_YX','parent','xk','yk','time']


    querys ={}
   
    querys["kmika"]     = "select round(avg(S_XY),2) as sxy,round(avg(S_YX),2) as syx, round(avg(xk),2) as xk,round(avg(yk),2) as yk, method as alg from results group by method"
    querys["tot_lo"]    = "select round(count(method),2)     as corr,method as alg from results where samples <= 200  group by method order by corr desc"
    querys["tot_mid"]   = "select round(count(method),2)     as corr,method as alg from results where samples > 200 and samples<= 500  group by method order by corr desc"
    querys["tot_hi"]    = "select round(count(method),2)     as corr,method as alg from results where samples > 500  group by method order by corr desc"
    
    querys["tub_lo"]    = "select round(count(method)/55.0,2)     as corr,method as alg from results where parent=0 and samples <= 500                     group by method order by corr desc"
    querys["tub_mid"]   = "select round(count(method)/34.0,2)     as corr,method as alg from results where parent=0 and samples >  200 and samples <= 500  group by method order by corr desc"
    querys["tub_hi"]    = "select round(count(method)/44.0,2)     as corr,method as alg from results where parent=0 and samples > 500                      group by method order by corr desc"
    
    querys["blocks"]    = "select round(count(method)/1200.0,2)     as corr,avg(xk),avg(time),method as alg, block  from results where parent=0  group by alg,block"
    querys["restarts"]  = "select method as alg, restarts, round(count(method)/50.0,2)     as corr,avg(xk),avg(time) from results where parent=0  group by alg,restarts"
    
    querys["sachs" ]    = "select round(count(method)/18.0,2)     as corr,method as alg from results where parent=0  group by method order by corr desc"
    querys["reged" ]    = "select round(count(method)/485.0,2)     as corr,method as alg from results where parent=0  group by method order by corr desc"

    querys["dream" ]    = "select round(count(method)/1024.0     ,2)     as corr,method as alg from results where parent=0  group by method order by corr desc"
    
    querys["tuebingen"] = "select round(count(method)/99.0,2)     as corr,method as alg from results where parent=0  group by method order by corr desc"
    querys["jagged"   ] = "select round(count(method)/27.0,2)     as corr,method as alg from results where parent=0  group by method order by corr desc"
    
    querys["qccd"     ] = "select round(count(method),2 ) as corr, folder as benchmark,method as alg from results where parent=0 group by method, benchmark order by benchmark, corr desc"
    querys["sim"      ] = "select round(count(method),2) as corr, folder as benchmark,method as alg from results where parent=0 group by method, benchmark order by benchmark, corr desc"
    
    querys["synthetic-all"]      = "select round(count(method)/1200.0,2) as corr, mech as mechanism,noise as noise,samples as samples,method as alg from results where parent=0 and (mechanism='gp_add' or mechanism='gp_mix') group by method,mechanism,noise,samples order by mechanism,noise,samples, corr desc"
    
    querys["synthetic-full"]      = "select round(count(method)/1200.0,2) as corr, method as alg from results where parent=0 and (mech='gp_add' or mech='gp_mix') group by method order by corr desc"
    
    
    querys["synthetic-mech"]     = "select round(count(method)/600.0,2) as corr, mech as mechanism,noise as noise,samples as samples,method as alg from results where parent=0 and (mechanism='gp_add' or mechanism='gp_mix') group by method,mechanism order by mechanism, corr desc"
    querys["synthetic-noise"]    = "select round(count(method)/400.0,2) as corr, mech as mechanism,noise as noise,samples as samples,method as alg from results where parent=0 and (mechanism='gp_add' or mechanism='gp_mix') group by method,noise order by noise, corr desc"
    querys["synthetic-samples"]  = "select round(count(method)/300.0,2) as corr, mech as mechanism,noise as noise,samples as samples,method as alg from results where parent=0 and (mechanism='gp_add' or mechanism='gp_mix') group by method,samples order by samples, corr desc"

    
    #q = sys.argv[2]
    res = experiment.query(querys[q])
    if "qccd" in q or "sim" in q: res=res.pivot(index='benchmark',columns='alg',values='corr')
    if q== "synthetic-mech": res=res.pivot(index='mechanism',columns='alg',values='corr')
    if q== "synthetic-noise": res=res.pivot(index='noise',columns='alg',values='corr')
    if q== "synthetic-samples": res=res.pivot(index='samples',columns='alg',values='corr')
    res = res.fillna(0)

    print(res)
    
    res.to_csv("./res/tabs/"+q+".txt", sep='\t', index=True)
    #for q in querys.keys():
    #    res = experiment.query(querys[q])
    #    print(res)
    return

if len(sys.argv)>2:
    consolidate(sys.argv[1],sys.argv[2])


'''
    exp_headers     = ['fname','tot','samples','so','oracle','prob','shd','sid','paid','tp','fp','fn','rmse','ir','predicted','graph']

    #experiment2 = Experiment([],'./res/src_res_mnar_1000.pkl',True)
    #df_combined = pd.concat([experiment.exp_list, experiment2.exp_list], ignore_index=True)
    #experiment.exp_list = df_combined

    #decide what to generate results on
    #metrics = ['nodes','noise','bins','samples']
    #qtys =['paid']#,'paid','aaid']
    #save = False

    #q1 = "select count(oracle),"+typ+", oracle,nodes,round(avg(sid),2) as sid,round(avg(paid),2) as paid, round(avg(rmse),2) as rmse, round(avg(ir),2) from results where rmse>-1 group by nodes, "+typ+", oracle order by "+typ+" desc,nodes,rmse"
    #q2 = "select count(oracle),"+typ+", oracle,round(avg(sid),2) as sid,round(avg(paid),2) as paid, round(avg(rmse),2) as sse, round(avg(ir),2) from results where rmse>-1 group by "+typ+", oracle order by "+typ+" asc,paid"
    #q3 = "select oracle,avg(paid) from results where oracle LIKE '%MIRACLE%'"
   
    for metric in metrics:
        for qty in qtys:
            #define query
            select_part = "select "    + metric     + ",method, round(avg("+qty+"),2) as "+qty+" from results "
            group_part  = "group by method," + metric     + " "
            order_part  = "order by "        +metric      + "," + qty

            q = select_part + group_part + order_part         #combine
            print(select_part);
            res = experiment.query(q)                      #execute
            #result = res.pivot(index=metric, columns='method', values=qty)
            print(res)
            if save:
                result.to_csv("./res/"+metric+"_"+qty+".tab", sep='\t', index=True)
            gc.collect()
            print(datetime.datetime.now())
            print("---------")
        
'''