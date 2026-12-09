#!/usr/bin/Rscript

##### Baselines

S = function(x.uns){
    sum = 0.0
    x = sort(x.uns)
    m = length(x)
    for(i in 1:(m-1)){
        sum = sum + logg(abs(x[i+1] - x[i]))
    }
    sum = sum * (1/(m-1))
    sum = sum + logg(m)
    return(sum)
}
IGCI = function(t){
    x = normX(t[,1], 1)
    y = normX(t[,2], 1)
    diffs = S(y) - S(x)
    causd = "--"
    if(diffs < 0){
        causd = "->"
    }else if(diffs > 0){
        causd = "<-"
    }
    return(list(cd=causd, epsilon=diffs))
}
IGCI_G = function(t){
    x = (t[,1] - mean(t[,1])) / sd(t[,1])
    y = (t[,2] - mean(t[,2])) / sd(t[,2])
    diffs = S(y) - S(x)
    causd = "--"
    if(diffs < 0){
        causd = "->"
    }else if(diffs > 0){
        causd = "<-"
    }
    return(list(cd=causd, epsilon=diffs))
}
CAMWrapper = function(t, params=NULL, scoreF=NULL){
    require("CAM")
    r = CAM(X=t)
    cd = "->"
    if(r$edgeList[1,1] == 2){
        cd = "<-"
    }
    return(list(eps=r$Score, cd=cd, nParams=1))
}

##### For Slope, Resit and QCCD we took the publicly available implementations.
