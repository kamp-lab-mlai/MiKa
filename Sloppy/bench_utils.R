#!/usr/bin/Rscript

source("utilities.R")
source("Sloppy.R")

##### Tübingen benchmark preprocessing

uv = c(1:51,56:70,72:104,106:108) ## univariate
uv = uv[!(uv %in% c(47,70,107))]  ## remove data pairs that are not continuous
ref = read.table("data/causal_tuebingen/README_polished.tab", sep="\t", header=F, stringsAsFactors = F)
meta = read.table("data/causal_tuebingen/pairmeta.txt")
ref.uv = ref[uv, ]
meta.uv = meta[uv, ]

readI = function(i, r=ref){
    f = paste(c("data/causal_tuebingen/", r$V1[i], ".txt"), collapse="")
    t = read.table(f, sep=" ", header=F, stringsAsFactors = F)
    return(t)
}

##### Decision rates

decision_rate_w = function(res, oneHalf=T){
    return(decision_rate(res$Correct, res$Eps, res$Cds, oneHalf=oneHalf))
}
decision_rate = function(corr, eps, cds, oneHalf=T){
    df = data.frame(A=corr, B=abs(eps), C=cds)
    df = df[with(df, order(-B)),]
    sum = 0
    dr = rep(0, dim(df)[1])
    for(i in 1:dim(df)[1]){
        if(df$C[i] == "--"){
            sum = sum + 0.5
            if(oneHalf){
                dr[i] = sum / i
            }else{
                if(i > 1){
                    dr[i] = dr[i-1]
                }else{
                    dr[i] = 1
                }
            }
        }else{
            sum = sum + df$A[i]
            dr[i] = sum / i
        }
    }
    return(dr)
}
### Weighted according to Tübingen data set
decision_rate_meta = function(res, uv=uv, oneHalf=T){
    corr = res$Correct
    eps = res$Eps
    cds = res$Cds
    df = data.frame(Uv=uv, A=corr, B=abs(eps), C=cds)
    df = df[with(df, order(-B)),]
    sum = 0
    total = 0
    step = rep(0, dim(df)[1])
    dr = rep(0, dim(df)[1])
    for(i in 1:dim(df)[1]){
        val = meta$V6[df$Uv[i]]
        total = total + val
        if(df$C[i] == "--"){
            sum = sum + 0.5 * val
            if(oneHalf){
                dr[i] = sum / total
            }else{
                dr[i] = dr[i-1]
            }
        }else{
            sum = sum + df$A[i] * val
            dr[i] = sum / total
        }
        step[i] = total
    }
    step = step / total
    return(list(D=c(1,dr), S=c(0,step)))
}

##### Helpers for SIM data sets from Mooij et al.

readS = function(i, dird){
    f = paste(c(dird, "/pair0", pmeta$V1[i], ".txt"), collapse="")
    if(i < 10){
        f = paste(c(dird, "/pair000", pmeta$V1[i], ".txt"), collapse="")
    }else if(i < 100){
        f = paste(c(dird, "/pair00", pmeta$V1[i], ".txt"), collapse="")
    }
    t = read.table(f, sep="", header=F, stringsAsFactors = F)
    return(t)
}
runSimTest = function(callF, scoreF=L02score, params=NULL, pmeta, dird){
    pair = rep("", 100)
    eps = rep(0, 100)
    cds = rep("--", 100)
    npar = rep(0,100)
    incorrP = rep(0,20)
    corrP = rep(0,20)
    for(i in 1:100){
        print(i)
        t = readS(i, dird)[,1:2]
        res = callF(t, scoreF=scoreF, params=params)
        pair[i] = uv[i]
        eps[i] = res$eps
        cds[i] = res$cd
        npar[i] = res$nParams
        parC = round(res$nParams)
        parC = min(parC,20)
        if(pmeta$V2[i] == 1){
            if(res$cd == "->"){
                print("Correct")
                corrP[parC] = corrP[parC] + 1
            }else{
                incorrP[parC] = incorrP[parC] + 1
            }
        }else{
            if(res$cd == "<-"){
                print("Correct")
                corrP[parC] = corrP[parC] + 1
            }else{
                incorrP[parC] = incorrP[parC] + 1
            }
        }
    }
    corr = rep(0,100)
    corr[pmeta$V2 == 1 & cds == "->"] = 1
    corr[pmeta$V2 == 2 & cds == "<-"] = 1
    print(sum(corr))
    print(sum(cds == "--"))
    simSlope = data.frame(Correct=corr, Eps=eps, Cds=cds)
    drsimS = decision_rate_w(simSlope, oneHalf=F)
    print(corrP)
    print(incorrP)
    return(list(acc=sum(corr) / 100, dr=drsimS, nPar=sum(npar)/100, accCorr=sum(corr)/(100-sum(cds == "--")), Corr=corr, Eps=abs(eps), parC=corrP, parI=incorrP))
}

##### Helpers for Simulated data sets from Tagasovska et al.

readQ = function(i, dird){
    f = paste(c(dird, "/pair_", i, ".txt"), collapse="")
    t = read.table(f, sep=",", header=T, stringsAsFactors = F)
    return(t[,2:3])
}
runQCCDTest = function(callF, scoreF=NULL, params=NULL, pmeta, dird){
    pair = rep("", 100)
    eps = rep(0, 100)
    cds = rep("--", 100)
    npar = rep(0,100)
    noiseM = rep(FALSE,100)
    incorrP = rep(0,20)
    corrP = rep(0,20)
    for(i in 1:100){
        print(i)
        t = readQ(i, dird)[,1:2]
        res = callF(t, scoreF=scoreF, params=params)
        pair[i] = uv[i]
        eps[i] = res$eps
        cds[i] = res$cd
        npar[i] = res$nParams
        parC = round(res$nParams)
        parC = min(parC,20)
        if(pmeta$V1[i] == 1){
            #noiseM[i] = res$M[1]
            if(res$cd == "->"){
                print("Correct")
                corrP[parC] = corrP[parC] + 1
            }else{
                incorrP[parC] = incorrP[parC] + 1
            }
        }else{
            #noiseM[i] = res$M[2]
            if(res$cd == "<-"){
                print("Correct")
                corrP[parC] = corrP[parC] + 1
            }else{
                incorrP[parC] = incorrP[parC] + 1
            }
        }
    }
    corr = rep(0,100)
    corr[pmeta$V1 == 1 & cds == "->"] = 1
    corr[pmeta$V1 == 0 & cds == "<-"] = 1
    print(sum(corr))
    print(sum(cds == "--"))
    simSlope = data.frame(Correct=corr, Eps=eps, Cds=cds)
    drsimS = decision_rate_w(simSlope, oneHalf=F)
    print(corrP)
    print(incorrP)
    return(list(acc=sum(corr) / 100, dr=drsimS, nPar=sum(npar)/100, accCorr=sum(corr)/(100-sum(cds == "--")), Corr=corr, Eps=abs(eps), parC=corrP, parI=incorrP))
}

