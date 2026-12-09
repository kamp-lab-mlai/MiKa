#!/usr/bin/Rscript

source("Sloppy.R")
source("bench_utils.R")


##### Test Tübingen benchmark

### init method
fun = SloppyS
par = list(stand=FALSE, alpha=0.00, nof=0, threshold=0.00)
scoreF=AICscore

### run benchmark
eps = rep(0, length(uv))
cds = rep("--", length(uv))
for(i in 1:length(uv)){
    print(uv[i])
    t = readI(uv[i])
    if(dim(t)[2] > 2){
        next
    }
    res = fun(t, params=par)
    eps[i] = res$eps
    cds[i] = res$cd
}
corr = rep(0,length(uv))
corr[ref.uv$V6 == cds] = 1
print(sum(corr))
print(sum(cds == "--"))
resultsSloppy = data.frame(Pair=uv, Correct=corr, Eps=eps, Cds=cds)
decision_rate = decision_rate_meta(res=resultsSloppy, uv=uv, oneHalf=F)
write.table(resultsSloppy, file="results/sloppy_benchmark.tab", row.names=F, quote=F, sep="\t")


####### Test all Sim

fun = SloppyS
fileF = "results/sloppy_synthetic.tab"
par = list(threshold=0.00, alpha=0.00, nof=0, stand=T)
sF=BICscore

## setup
datas = c("SIM", "SIM-G", "SIM-ln", "SIM-c", "AN", "AN-s", "LS", "LS-s", "MN-U")
df = data.frame(DS=datas, Acc=rep(0,9), AccDec=rep(0,9), nPar=rep(0,9))
parC = rep(0,20)
parI = rep(0,20)

#### Sim
dird = "data/Benchmark_simulated/SIM"
pmeta = read.table(paste(dird, "/pairmeta.txt", sep=""))
res7 = runSimTest(callF=fun, scoreF=sF, params=par, dird=dird, pmeta=pmeta)
df$Acc[1] = res7$acc
df$AccDec[1] = res7$accCorr
df$nPar[1] = res7$nPar
dfCorr = data.frame(C=res7$Corr, E=abs(res7$Eps))
write.table(df, file=fileF, row.names=F, quote=F, sep="\t")
dird = "data/Benchmark_simulated/SIM-G"
pmeta = read.table(paste(dird, "/pairmeta.txt", sep=""))
res8 = runSimTest(callF=fun, scoreF=sF, params=par, dird=dird, pmeta=pmeta)
df$Acc[2] = res8$acc
df$AccDec[2] = res8$accCorr
df$nPar[2] = res8$nPar
dfCorr_new = data.frame(C=res8$Corr, E=abs(res8$Eps))
dfCorr = rbind(dfCorr, dfCorr_new)
write.table(df, file=fileF, row.names=F, quote=F, sep="\t")
dird = "data/Benchmark_simulated/SIM-ln"
pmeta = read.table(paste(dird, "/pairmeta.txt", sep=""))
res9 = runSimTest(callF=fun, scoreF=sF, params=par, dird=dird, pmeta=pmeta)
df$Acc[3] = res9$acc
df$AccDec[3] = res9$accCorr
df$nPar[3] = res9$nPar
dfCorr_new = data.frame(C=res9$Corr, E=abs(res9$Eps))
dfCorr = rbind(dfCorr, dfCorr_new)
write.table(df, file=fileF, row.names=F, quote=F, sep="\t")
dird = "data/Benchmark_simulated/SIM-c"
pmeta = read.table(paste(dird, "/pairmeta.txt", sep=""))
res10 = runSimTest(callF=fun, scoreF=sF, params=par, dird=dird, pmeta=pmeta)
df$Acc[4] = res10$acc
df$AccDec[4] = res10$accCorr
df$nPar[4] = res10$nPar
dfCorr_new = data.frame(C=res10$Corr, E=abs(res10$Eps))
dfCorr = rbind(dfCorr, dfCorr_new)
write.table(df, file=fileF, row.names=F, quote=F, sep="\t")

#### Sim QCCD
dird = "data/ANLSMN_pairs/AN"
pmeta = read.table(paste(dird, "/pairs_gt.txt", sep=""))
res1 = runQCCDTest(callF=fun, scoreF=sF, params=par, dird=dird, pmeta=pmeta)
df$Acc[5] = res1$acc
df$AccDec[5] = res1$accCorr
df$nPar[5] = res1$nPar
dfCorr_new = data.frame(C=res1$Corr, E=abs(res1$Eps))
dfCorr = rbind(dfCorr, dfCorr_new)
write.table(df, file=fileF, row.names=F, quote=F, sep="\t")
dird = "data/ANLSMN_pairs/AN-s"
pmeta = read.table(paste(dird, "/pairs_gt.txt", sep=""))
res2 = runQCCDTest(callF=fun, scoreF=sF, params=par, dird=dird, pmeta=pmeta)
df$Acc[6] = res2$acc
df$AccDec[6] = res2$accCorr
df$nPar[6] = res2$nPar
dfCorr_new = data.frame(C=res2$Corr, E=abs(res2$Eps))
dfCorr = rbind(dfCorr, dfCorr_new)
write.table(df, file=fileF, row.names=F, quote=F, sep="\t")
dird = "data/ANLSMN_pairs/LS"
pmeta = read.table(paste(dird, "/pairs_gt.txt", sep=""))
res3 = runQCCDTest(callF=fun, scoreF=sF, params=par, dird=dird, pmeta=pmeta)
df$Acc[7] = res3$acc
df$AccDec[7] = res3$accCorr
df$nPar[7] = res3$nPar
dfCorr_new = data.frame(C=res3$Corr, E=abs(res3$Eps))
dfCorr = rbind(dfCorr, dfCorr_new)
write.table(df, file=fileF, row.names=F, quote=F, sep="\t")
dird = "data/ANLSMN_pairs/LS-s"
pmeta = read.table(paste(dird, "/pairs_gt.txt", sep=""))
res4 = runQCCDTest(callF=fun, scoreF=sF, params=par, dird=dird, pmeta=pmeta)
df$Acc[8] = res4$acc
df$AccDec[8] = res4$accCorr
df$nPar[8] = res4$nPar
dfCorr_new = data.frame(C=res4$Corr, E=abs(res4$Eps))
dfCorr = rbind(dfCorr, dfCorr_new)
write.table(df, file=fileF, row.names=F, quote=F, sep="\t")
dird = "data/ANLSMN_pairs/MN-U"
pmeta = read.table(paste(dird, "/pairs_gt.txt", sep=""))
res5 = runQCCDTest(callF=fun, scoreF=sF, params=par, dird=dird, pmeta=pmeta)
df$Acc[9] = res5$acc
df$AccDec[9] = res5$accCorr
df$nPar[9] = res5$nPar
dfCorr_new = data.frame(C=res5$Corr, E=abs(res5$Eps))
dfCorr = rbind(dfCorr, dfCorr_new)
write.table(df, file=fileF, row.names=F, quote=F, sep="\t")

## accumulate all decision rates
drs = data.frame(Decision=1:100, SIM=res7$dr, SIMG=res8$dr, SIMln=res9$dr, SIMc=res10$dr, AN=res1$dr, ANs=res2$dr, LS=res3$dr, LSs=res4$dr, MNu=res5$dr)

write.table(drs, file="results/decision_rates_synthetic.tab", row.names=F, quote=F, sep="\t")
