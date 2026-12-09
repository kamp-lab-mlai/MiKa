from cdt.data import load_dataset as cdt_data
from cdt.data import CausalPairGenerator
import numpy as np
import gc
import sys
from utils import plot_cloud
def gaussian_cause(points):
    """Init a root cause with a Gaussian."""
    return np.random.randn(points).reshape((-1,1))

class DataFactory:

    SYNTHETIC   = 1
    TUEBINGEN   = 2
    SACHS       = 3
    REGED       = 4
    DREAM       = 5
    DREAM_BI    = 6

    @staticmethod
    def load_data(data_id,pairs=100,samples=1000,mech='nn',noise='normal',noise_coeff=0.25,):
        dt_list = []

        if data_id == DataFactory.SYNTHETIC:
            generator    = CausalPairGenerator(causal_mechanism=mech,noise=gaussian_cause,noise_coeff=noise_coeff) #noise (str or function) – type of noise to use in the generative process (‘normal’, ‘uniform’ or a custom noise function).
            data, labels = generator.generate(npairs=pairs, npoints=samples)
            fname = './res/syn_'+mech+".pkl"
        elif data_id == DataFactory.TUEBINGEN:
            data, labels = cdt_data('tuebingen')
            fname = './res/tuebingen.pkl'
        elif data_id == DataFactory.SACHS:
            
            s_data, s_graph = cdt_data('sachs')
            fname = './res/sachs.pkl'
            parents = s_graph.adj.keys()
            for pa_k in parents:
                children_dict = s_graph.adj[pa_k]
                for ch in children_dict.keys():
                    #print(pa_k,'->',ch)
                    pa_col = np.array(s_data[pa_k]).reshape((-1,1))
                    ch_col = np.array(s_data[ch]).reshape((-1,1))
                    dt = np.hstack((pa_col,ch_col))
                    #print(dt.shape)
                    dt_list.append(dt.copy())
                    
            
            return dt_list,fname
        
        elif data_id == DataFactory.DREAM:
            for di in range(1,6):
                s_data, s_graph = cdt_data('dream4-'+str(di))
                fname = './res/dream.pkl'
                parents = s_graph.adj.keys()
                print("Graph: ",len(parents))
                #import ipdb;ipdb.set_trace()
                #continue
                for pa_k in parents:
                    children_dict = s_graph.adj[pa_k]
                    #if len(children_dict)==1: #we only use the bivariate cases
                    for ch in children_dict.keys():
                        #print(pa_k,'->',ch)
                        pa_col = np.array(s_data[pa_k]).reshape((-1,1))
                        ch_col = np.array(s_data[ch]).reshape((-1,1))
                        dt = np.hstack((pa_col,ch_col))
                        #print(dt.shape)
                        dt_list.append(dt.copy())
                print(len(dt_list))
                    
            print(len(dt_list)," pairs were loaded..")

            return dt_list,fname
        
        elif data_id == DataFactory.REGED:
            fname = "./res/reged.pkl"
            #d5    = np.genfromtxt('./data/reged/reged5a.txt',delimiter=",")
            #g5    = np.genfromtxt('./data/reged/reged5_truth.txt',delimiter=",")
            #for i in range(5):
            #    for j in range(5):
            #        if g5[i,j]==1:
            #            pa_col = d5[:,i].reshape((-1,1))
            #            ch_col = d5[:,j].reshape((-1,1))
            #            dt = np.hstack((pa_col,ch_col))
            #            dt_list.append(dt.copy())
                        
                        
            d15  = np.genfromtxt('./data/reged/reged0.txt',delimiter=" ")
            g15 = np.genfromtxt('./data/reged/reged0_truth.txt',delimiter="\t",dtype=int)
            #import ipdb;ipdb.set_trace()
            
            graph = np.zeros((d15.shape[1],d15.shape[1]))
            for i in range(len(g15)):
                pa_idx = g15[i,0] - 1 #index starts with 1
                ch_idx = g15[i,1] - 1
                if pa_idx!=999 and ch_idx!=999:
                    graph[pa_idx,ch_idx]=1
                    
            single_pa_ch = np.where(np.sum(graph,axis=0)==1)[0]
            #import ipdb;ipdb.set_trace()
            

            for i in range(len(g15)):
                pa_idx = g15[i,0] - 1 #index starts with 1
                ch_idx = g15[i,1] - 1
                
                if ch_idx==999 or pa_idx==999: continue
                if ch_idx not in single_pa_ch: continue
                pa_col = d15[0:5000,pa_idx].reshape((-1,1))
                ch_col = d15[0:5000,ch_idx].reshape((-1,1))
                #plot_cloud(i+1,pa_col,ch_col)
                dt = np.hstack((pa_col,ch_col))
                dt_list.append(dt.copy())
                
                
            #cols = d15.shape[1]
            #for i in range(cols):
            #    for j in range(cols):
            #        if g15[i,j]==1:
            #            pa_col = d15[:,i].reshape((-1,1))
            #            ch_col = d15[:,j].reshape((-1,1))
            #            dt = np.hstack((pa_col,ch_col))
            #            dt_list.append(dt.copy())

            #import ipdb;ipdb.set_trace()
            print(len(dt_list)," pairs were loaded..")
            return dt_list,fname
                        
                     
        else:
            raise Exception("DataFactory received an unknown identifier for data loading")
            
        labels = labels.to_numpy().reshape(-1)
        #For the sake of ease of computation, we always keep dataset to be A -> B
        save_dir = './data/'+mech+'/exp_'+noise+'_'+str(noise_coeff)+"_"
        for i in range(len(labels)):
            #import ipdb;ipdb.set_trace();
            dt = np.vstack((data.iloc[i][0],data.iloc[i][1])).T  #extract the row and make it its own numpy array
            
            if labels[i]!=1:                                   #swap the rows if its B->A, update the label likewise
                dt[:,[0,1]] = dt[:,[1,0]]
                labels[i]=1
            dt_list.append(dt)    
            
            if data_id != DataFactory.TUEBINGEN:
                save_path = save_dir+str(i+1)+".txt"
                print("Saving to: ",save_path)
                np.savetxt(save_path, dt.copy(),delimiter = ",")

        return dt_list,fname
    
    
    def load_presaved(data_id,pairs=100,samples=1000,mech='nn',noise='normal',noise_coeff=0.25,):
        dt_list = []

        if data_id == DataFactory.SYNTHETIC:
            fname = './res/syn_'+mech+".pkl"
        else:
            raise Exception("DataFactory received an unknown identifier for data loading")
            
        save_dir = './data/'+mech+'/exp_'+noise+'_'+str(noise_coeff)+"_"
        for i in range(0,pairs):
            save_path = save_dir+str(i+1)+".txt"
            #print("Loading from: ",save_path)
            dt = np.loadtxt(save_path,delimiter=",", dtype=float)
            dt_list.append(dt)

        return dt_list,fname
            
            

