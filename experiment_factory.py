
class ExperimentFactory:
    
    def full_setup():
        mechs           = ['gp_add','gp_mix']
        noises          = [0.1,0.2,0.3]
        rcount           = [100,200,500,1000]
        file_count      = 50
        pkl_name        = './res/synthetic.pkl'
        
        return mechs,noises,rcount,file_count,pkl_name
    
    def block_setup():
        mechs           = ['gp_add','gp_mix']
        noises          = [0.1,0.2,0.3]
        rcount           = [100,200,500,1000]
        file_count      = 50
        pkl_name        = './res/blocks.pkl'
        blocks          = [1,5,10,15,20]
        
        return mechs,noises,rcount,file_count,pkl_name,blocks
    
    def restart_setup():
        mechs           = ['gp_add']
        noises          = [0.2]
        rcount          = [1000]
        file_count      = 50
        pkl_name        = './res/restarts.pkl'
        restarts        = [1,3,5,10,20]
        
        return mechs,noises,rcount,file_count,pkl_name,restarts
    
    def k_setup():
        mechs           = ['gp_add']
        noises          = [0.2]
        rcount           = [1000]
        file_count      = 50
        pkl_name        = './res/fixedK.pkl'
        k_grid          = [1,5,10,15,20]
        
        return mechs,noises,rcount,file_count,pkl_name,k_grid
