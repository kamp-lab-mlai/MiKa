#!/usr/bin/Rscript
#!/usr/bin/Rscript

sysouts = T



### na to zero
naTo0 = function(c){
    c[is.na(c)] = 0
    return(c)
}

###### Normalization
normX = function(x, n){
    if(min(x) == max(x)){
        return( rep(n, length(x)) )
    }else{
        return( ((x-min(x)) / (max(x) - min(x))) * n )
    }
}

logg = function(x){
    if(x == 0){
        return(0)
    }else{
        return(log2(x))
    }
}
log2fac = function(n){
    sum = 0
    for(i in 2:n){
        sum = sum + logg(i)
    }
    return(sum)
}
log2nChoosek = function(n, k){
    if(k > n | k == 0){
        return(0)
    }else{
        return(log2fac(n) - log2fac(k) - log2fac(n-k))
    }
}
logN = function(z){
    z = ceiling(z)
    if(z < 1){
        return(0)
    }else{
        logstar = logg(z)
        sum = logstar
        while(logstar > 0){
            logstar = logg(logstar)
            sum = sum + logstar
        }
        return(sum + logg(2.865064))
    }
}

fitTestWMW = function(y,x,cycles=100,alpha=0.05){
    set.seed(1234)
    sigCount = 0
    for(i in 1:cycles){
        random_permutation = sample(length(x))
        cp = ceiling(length(x) / 2)
        x.train = x[random_permutation[1:cp]]
        y.train = y[random_permutation[1:cp]]
        x.test  = x[random_permutation[(cp+1):length(x)]]
        y.test  = y[random_permutation[(cp+1):length(x)]]
        res = findBestFit(y.train,x.train)
        err.train = (y.train - fofx(x.train, res$par))^2
        err.test  = (y.test  - fofx(x.test,  res$par))^2
        wmw.res = wilcox.test(err.train, err.test, alternative="two.sided")
        p.value = wmw.res$p.value
        if(!is.na(p.value) & p.value < alpha){
            sigCount = sigCount + 1
        }
    }
    return(sigCount/cycles)
}

getDuplicatePositions = function(x){
    last = x[1]
    pos = 0
    s = ""
    for(i in 2:length(x)){
        if(x[i] != last){
            last = x[i]
            if(i - (pos + 1) > 1){
                k = paste(pos, (i-1), sep=":")
                if(nchar(s) > 0){
                    s = paste(s, k, sep=";")
                }else{
                    s = k
                }
            }
            pos = i - 1
        }
    }
    # last elem involved
    if((pos + 1) != length(x)){
        k = paste(pos, length(x), sep=":")
        if(nchar(s) > 0){
            s = paste(s, k, sep=";")
        }else{
            s = k
        }
    }
    return(s)
}

###### Entropy and conditional entropy
entropy = function(x){
    x.unique = unique(sort(x))
    N = length(x)
    H = 0
    for(i in 1:length(x.unique)){
        frac = sum(x == x.unique[i]) / N
        H = H - (frac * logg(frac))
    }
    return(H)
}
conditionalEntropy = function(x,y){
    y.unique = unique(sort(y))
    N = length(y)
    H = 0
    for(i in 1:length(y.unique)){
        xiy = x[y == y.unique[i]]
        H = H + ( (length(xiy) / N) * entropy(xiy) )
    }
    return(H)
}

###### Discretization
equiWidthBinning = function(dataset, bins){
    newd = cut(dataset, bins)
    return(as.numeric(newd))
}

###### Helper
getMeanOccurance = function(){
    df = data.frame(I=uv, X1=rep(0,length(uv)), SD1=rep(0,length(uv)), X2=rep(0,length(uv)), SD2=rep(0,length(uv)), R=ref.uv$V6)
    for(i in 1:length(uv)){
        t = readI(uv[i])
        df$X1[i] = mean(table(t[,1]))
        df$SD1[i] = sd(table(t[,1]))
        df$X2[i] = mean(table(t[,2]))
        df$SD2[i] = sd(table(t[,2]))
    }
    return(df)
}
getMinOccurance = function(){
    df = data.frame(I=uv, X1=rep(0,length(uv)), SD1=rep(0,length(uv)), X2=rep(0,length(uv)), SD2=rep(0,length(uv)), R=ref.uv$V6)
    for(i in 1:length(uv)){
        t = readI(uv[i])
        df$X1[i] = min(table(t[,1]))
        df$SD1[i] = sd(table(t[,1]))
        df$X2[i] = min(table(t[,2]))
        df$SD2[i] = sd(table(t[,2]))
    }
    return(df)
}
getDims = function(){
    df = data.frame(I=uv, L=rep(0,length(uv)))
    for(i in 1:length(uv)){
        t = readI(uv[i])
        df$L[i] = dim(t)[1]
    }
    return(df)
}

###### Calculate decision rate (-- = 1/2)
decision_rate_w = function(res){
    return(decision_rate(res$Correct, res$Eps, res$Cds))
}
decision_rate = function(corr, eps, cds){
    df = data.frame(A=corr, B=abs(eps), C=cds)
    df = df[with(df, order(-B)),]
    sum = 0
    dr = rep(0, dim(df)[1])
    for(i in 1:dim(df)[1]){
        if(df$C[i] == "--"){
            sum = sum + 0.5
        }else{
            sum = sum + df$A[i]
        }
        dr[i] = sum / i
    }
    return(c(1,dr))
}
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
decision_rate_meta_pos = function(res, uv=uv){
    corr = res$Correct
    eps = res$Eps
    cds = res$Cds
    df = data.frame(Uv=uv, A=corr, B=abs(eps), C=cds)
    df = df[with(df, order(B)),]
    sum = 0
    total = 0
    step = rep(0, dim(df)[1])
    dr = rep(0, dim(df)[1])
    for(i in 1:dim(df)[1]){
        val = meta$V6[df$Uv[i]]
        total = total + val
        if(df$C[i] == "--"){
            sum = sum + 0.5 * val
        }else{
            sum = sum + df$A[i] * val
        }
        dr[i] = sum / total
        step[i] = total
    }
    step = step / total
    return(list(D=c(1,dr), S=c(0,step)))
}
decision_rate_w_pos = function(res){
    corr = res$Correct
    eps = res$Eps
    cds = res$Cds
    df = data.frame(A=corr, B=abs(eps), C=cds)
    df = df[with(df, order(B)),]
    sum = 0
    dr = rep(0, dim(df)[1])
    for(i in 1:dim(df)[1]){
        if(df$C[i] == "--"){
            sum = sum + 0.5
        }else{
            sum = sum + df$A[i]
        }
        dr[i] = sum / i
    }
    return(c(1,dr))
}

###### SSE
SSE = function(x, yhead){
    e = sum((x-yhead)^2)
    return(e)
}

###### PlotI
plotI = function(i){plot(readI(i))}

###### MDL score
resolution = 0.01
setResolution = function(val){
    resolution <<- val
}
gaussian_score_emp = function(x){
    sse = SSE(x, mean(x))
    var = sse / length(x)
    sigma = sqrt(var)
    return(gaussian_score(sigma, x))
}
gaussian_score = function(sigma, x){
    sse = SSE(x, mean(x))
    n = length(x)
    sigmasq = sigma^2
    if(sse == 0.0 | sigmasq == 0.0){
        return(0.0)
    }else{
        err = (sse / (2 * sigmasq * log(2))) + ((n/2) * logg(2 * pi * sigmasq)) - n * logg(resolution)
        return(err)
    }
}
gaussian_score_emp_sse = function(sse, n){
    var = sse / n
    sigma = sqrt(var)
    return(gaussian_score_sse(sigma, sse, n))
}

gaussian_score_sse = function(sigma, sse, n){
    sigmasq = sigma^2
    if(sse == 0.0 | sigmasq == 0.0){
        return(0.0)
    }else{
        err = (sse / (2 * sigmasq * log(2))) + ((n/2) * logg(2 * pi * sigmasq)) - n * logg(resolution)
        return(max(err,0))
    }
}
parameterScore = function(model){
    sum = 0
    coeff = naTo0(model$coefficients)
    for(c in coeff){
        if(c != 0){
            ca = abs(c)
            cdummy = ca
            prec = 1
            while(cdummy < 1000){
                cdummy = cdummy * 10
                prec = prec + 1
            }
            sum = sum + logN(cdummy) + logN(prec) + 1
        }
    }
    return(sum)
}

### igci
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
normalize = function(tt){
    t = tt
    # normalize to mean 0 and sd 1
    for(j in 1:(dim(t)[2])){
        t[,j] = as.numeric(t[,j])
        t[,j] = (t[,j] - min(t[,j])) / (max(t[,j]) - min(t[,j]))
    }
    return(t)
}

## mindiff
mindiff = function(x){
    xs = sort(x)
    diff = 0.01
    for(i in 1:(length(x)-1)){
        new_diff = xs[i+1] - xs[i]
        #print(new_diff)
        #print(xs[i+1])
        if(new_diff != 0 & new_diff < diff){
            diff = new_diff
        }
    }
    return(diff)
}
data_precision = function(x){
    precision = 1
    set = x != round(x)
    x = x[set]
    while(length(x) > 0){
        precision = precision / 10
        x = 10 * x
        set = x != round(x)
        x = x[set]
    }
    return(precision)
}

##### IGCI
IGCI = function(t){
    t = normalize(t)
    diffs = S(t[,2]) - S(t[,1])
    causd = "--"
    if(diffs < 0){
        causd = "->"
    }else if(diffs > 0){
        causd = "<-"
    }
    return(list(cd=causd, epsilon=diffs))
}


##### Infer the best model

# number of function classes
NOFC = 8

##Params:
# a + bx + cx^2 + dx^3 + e*exp(x) + fx^-1 + gx^-2 + hx^-3 + ilog(x)
fofx = function(x, p){
    x.neg = x
    x.neg[x == 0] = resolution
    y.head = p$a + p$b * x + p$c * (x^2) + p$d * (x^3) + p$e * (exp(x)) + p$f * (x.neg^(-1)) + p$g * (x.neg^(-2)) + p$h * (x.neg^(-3)) + p$i*log(x.neg)
    #if(p$per != 0){
    #    y.head = y.head + p$si * sin(2*pi/p$per*x) + p$co * cos(2*pi/p$per*x)
    #}
    return(y.head)
}
fofX = function(X, coeff){
    
    return(y.head)
}

paramsInit = function(){
    return(list(a=0, b=0, c=0, d=0, e=0, f=0, g=0, h=0, i=0, per=0, si=0, co=0))
}
generateBinVector = function(k, l){
    bv = rep(0,l)
    i = l
    while(k > 0){
        r = 2^(i-1)
        if(k >= r){
            bv[i] = 1
            k = k - r
        }
        i = i - 1
    }
    return(bv)
}
getFunctionIndex = function(p){
    if(abs(p$b) > 0){
        return(1)
    }else if(abs(p$c) > 0){
        return(2)
    }else if(abs(p$d) > 0){
        return(3)
    }else if(abs(p$e) > 0){
        return(4)
    }else if(abs(p$f) > 0){
        return(5)
    }else if(abs(p$g) > 0){
        return(6)
    }else if(abs(p$h) > 0){
        return(7)
    }else if(abs(p$i) > 0){
        return(8)
    }else{
        return(0)
    }
}
###### Best fit
constantFit = function(y,x){
    m = lm(y~1)
    params = paramsInit()
    sse = tail(anova(m)[,2],1)
    coeff = naTo0(m$coefficients)
    params$a = coeff[1]
    yhead = y - fofx(x, params)
    rsq=log(1/sqrt(1-summary(m)$r.squared))
    res = list(sse=sse, model=parameterScore(m), par=params, residuals=yhead, gain=rsq)
    return(res)
}
fitLin = function(y,x){
    m = lm(y~x)
    params = paramsInit()
    sse = tail(anova(m)[,2],1)
    coeff = naTo0(m$coefficients)
    params$a = coeff[1]
    params$b = coeff[2]
    yhead = y - fofx(x, params)
    rsq=log(1/sqrt(1-summary(m)$r.squared))
    res = list(sse=sse, model=parameterScore(m), par=params, residuals=yhead, gain=rsq)
    return(res)
}
fitQuad = function(y,x){
    m = lm(y~I(x^2))
    params = paramsInit()
    sse = tail(anova(m)[,2],1)
    coeff = naTo0(m$coefficients)
    params$a = coeff[1]
    params$c = coeff[2]
    yhead = y - fofx(x, params)
    rsq=log(1/sqrt(1-summary(m)$r.squared))
    res = list(sse=sse, model=parameterScore(m), par=params, residuals=yhead, gain=rsq)
    return(res)
}
fitCub = function(y,x){
    m = lm(y~I(x^3))
    params = paramsInit()
    sse = tail(anova(m)[,2],1)
    coeff = naTo0(m$coefficients)
    params$a = coeff[1]
    params$d = coeff[2]
    yhead = y - fofx(x, params)
    rsq=log(1/sqrt(1-summary(m)$r.squared))
    res = list(sse=sse, model=parameterScore(m), par=params, residuals=yhead, gain=rsq)
    return(res)
}
fitExp = function(y,x){
    xe = exp(x)
    if(sum(is.infinite(xe)) > 0 | sum(is.nan(xe)) > 0){
        return(list(sse=-1))
    }
    m = lm(y~xe)
    params = paramsInit()
    sse = tail(anova(m)[,2],1)
    coeff = naTo0(m$coefficients)
    params$a = coeff[1]
    params$e = coeff[2]
    yhead = y - fofx(x, params)
    rsq=log(1/sqrt(1-summary(m)$r.squared))
    res = list(sse=sse, model=parameterScore(m), par=params, residuals=yhead, gain=rsq)
    return(res)
}
fitNegLin = function(y,x){
    x[x == 0] = resolution
    xe = x^(-1)
    if(sum(is.infinite(xe)) > 0 | sum(is.nan(xe)) > 0){
        return(list(sse=-1))
    }
    m = lm(y~xe)
    params = paramsInit()
    sse = tail(anova(m)[,2],1)
    coeff = naTo0(m$coefficients)
    params$a = coeff[1]
    params$f = coeff[2]
    yhead = y - fofx(x, params)
    rsq=log(1/sqrt(1-summary(m)$r.squared))
    res = list(sse=sse, model=parameterScore(m), par=params, residuals=yhead, gain=rsq)
    return(res)
}
fitNegQuad = function(y,x){
    x[x == 0] = resolution
    xe = x^(-2)
    if(sum(is.infinite(xe)) > 0 | sum(is.nan(xe)) > 0){
        return(list(sse=-1))
    }
    m = lm(y~xe)
    params = paramsInit()
    sse = tail(anova(m)[,2],1)
    coeff = naTo0(m$coefficients)
    params$a = coeff[1]
    params$g = coeff[2]
    yhead = y - fofx(x, params)
    rsq=log(1/sqrt(1-summary(m)$r.squared))
    res = list(sse=sse, model=parameterScore(m), par=params, residuals=yhead, gain=rsq)
    return(res)
}
fitNegCub = function(y,x){
    x[x == 0] = resolution
    xe = x^(-3)
    if(sum(is.infinite(xe)) > 0 | sum(is.nan(xe)) > 0){
        return(list(sse=-1))
    }
    m = lm(y~xe)
    params = paramsInit()
    sse = tail(anova(m)[,2],1)
    coeff = naTo0(m$coefficients)
    params$a = coeff[1]
    params$h = coeff[2]
    yhead = y - fofx(x, params)
    rsq=log(1/sqrt(1-summary(m)$r.squared))
    res = list(sse=sse, model=parameterScore(m), par=params, residuals=yhead, gain=rsq)
    return(res)
}
fitLog = function(y,x){
    x[x == 0] = resolution
    xe = log(x)
    if(sum(is.infinite(xe)) > 0 | sum(is.nan(xe)) > 0){
        return(list(sse=-1))
    }
    m = lm(y~xe)
    params = paramsInit()
    sse = tail(anova(m)[,2],1)
    coeff = naTo0(m$coefficients)
    params$a = coeff[1]
    params$i = coeff[2]
    yhead = y - fofx(x, params)
    rsq=log(1/sqrt(1-summary(m)$r.squared))
    res = list(sse=sse, model=parameterScore(m), par=params, residuals=yhead, gain=rsq)
    return(res)
}
fitGeneric = function(y,X,pos){
    keep = rep(T,length(pos))
    for(i in 1:length(pos)){
        if(sum(is.infinite(X[,i])) > 0 | sum(is.nan(X[,i])) > 0){
            keep[i] = F
        }
    }
    m = lm(y~1)
    pos = pos[keep]
    X = data.frame(X[,keep])
    if(sum(keep) > 0){
        m = lm(y~.,X)
    }
    params = paramsInit()
    sse = tail(anova(m)[,2],1)
    coeff = naTo0(m$coefficients)
    pos = c(1,pos)
    for(i in 1:length(pos)){
        params[[pos[i]]] = coeff[i]
    }
    res = list(sse=sse, model=parameterScore(m), par=params)
    return(res)
}
fitI = function(y,x,i){
    if(i > NOFC | i < 1){
        return(NULL)
    }else{
        if(i == 0){
            return(constantFit(y,x))
        }else if(i == 1){
            return(fitLin(y,x))
        }else if(i == 2){
            return(fitQuad(y,x))
        }else if(i == 3){
            return(fitCub(y,x))
        }else if(i == 4){
            return(fitExp(y,x))
        }else if(i == 5){
            return(fitNegLin(y,x))
        }else if(i == 6){
            return(fitNegQuad(y,x))
        }else if(i == 7){
            return(fitNegCub(y,x))
        }else{
            return(fitLog(y,x))
        }
    }
}
findBestFit = function(y,x,nof=NOFC){
    rr = fitI(y,x,1)
    s = gaussian_score_emp_sse(rr$sse, length(x)) + rr$model
    for(i in 2:nof){
        rr2 = fitI(y,x,i)
        if(rr2$sse == -1){
            next
        }
        s2 = gaussian_score_emp_sse(rr2$sse, length(x)) + rr2$model
        if(s2 < s){
            s = s2
            rr = rr2
        }
    }
    return(rr)
}
findBestMixedFit = function(y,x,nof=NOFC){
    x2 = x
    x2[x2 == 0] = resolution
    df = data.frame(x=x, x2=x^2, x3=x^3, expx=exp(x2), xm1=x2^(-1), xm2=x2^(-2), xm3=x2^(-3), logx=log(x2))
    params = c(2:(nof+1))
    res_o = fitI(y,x,1)
    score = gaussian_score_emp_sse(res_o$sse, length(x)) + res_o$model
    for(i in 2:((2^nof)-1)){
        setup = generateBinVector(i, nof)
        currX = data.frame(df[,setup == 1])
        currPos = params[setup == 1]
        res = fitGeneric(y,currX,currPos)
        if(res$sse == -1){
            next
        }
        curr_score = gaussian_score_emp_sse(res$sse, length(x)) + res$model
        if(curr_score < score){
            score = curr_score
            res_o = res
        }
    }
    return(res_o)
}

fitComparison = function(fit, l, lx, score, bins_old, nof=NOFC){
    newScore = gaussian_score_emp_sse(fit$sse, l) + fit$model
    if(bins_old <= 1){
        newScore = newScore + logg(nof)
    }
    delta = newScore - score + log2nChoosek(lx-1, bins_old+1) + logN(bins_old+1) - logN(bins_old) - log2nChoosek(lx-1, bins_old)
    return(delta)
}

fitWrapper = function(y,x,nof=NOFC,bestFit=findBestFit){
    minNum = 50000
    maxX = max(x)
    xf = round(x*100000)
    tx = table(xf)
    if(length(tx) <= 2){  ## binary data
        return(list(s=0, b=-2, p=-2))
    }
    mx = mean(tx)
    sd = sd(tx)
    lx = length(x)
    res = bestFit(y,x,nof=nof)
    fun = getFunctionIndex(res$par)
    score = gaussian_score_emp_sse(res$sse, length(x))
    #print(score)
    modelCosts = logN(1) + res$model
    costs = score + modelCosts
    xi = xf %in% as.numeric(names(tx)[tx >= minNum])
    xfg = xf[xi]
    xg = x[xi]
    yg = y[xi]
    scores = rep(score, nof)
    bins = rep(1,nof)
    for(e in unique(sort(xfg))){
        ones = xfg == e
        yt = sort(yg[ones])
        xt = normX(1:length(yt), 10) - 5.0
        curr_l = length(xt)
        old_sse = sum((yg[ones] - fofx(xg[ones], res$par))^2)
        old_score = gaussian_score_emp_sse(old_sse, curr_l)
        for(i in 1:(nof)){
            fit = fitI(yt, xt, i)
            if(fit$sse == -1){
                next
            }
            sFit = fitComparison(fit, curr_l, lx, old_score, bins[i],nof=nof)
            if(sFit < 0){
                bins[i] = bins[i] + 1
                scores[i] = scores[i] + sFit
            }
        }
    }
    # correct for all divided
    for(j in 1:length(bins)){
        if(bins[j] > length(tx)){
            bins[j] = bins[j] - 1
        }
    }
    i = which(scores == min(scores))[1]
    score = scores[i]
    costs = score
    potential_bins = sum(tx >= minNum)
    if(potential_bins != length(tx)){
        potential_bins = potential_bins + 1
    }
    if(bins[i] > 1){
        fun = i
    }
    return(list(s=score, b=bins[i], p=potential_bins, f=fun))
}

defaultScore = function(x, v=1){
    score = 0 #min(gaussian_score(x), -logg(resolution) * length(x))
    if(v == 2){
        score = gaussian_score(x)
    }else{
        score = -logg(resolution) * length(x)
    }
    return(score)
}

### Slope algorithm
# @t two dim data frame containing x and y
# @mixedFunctions cosider all possible combinations of functions, i.e. f(y) = ax + b*log(x) + c*x^-3
# @nof nof=6 refers to the version of the conference paper; nof 8 to the journal version
# @alpha alpha cut off for sginificance test based on absolute difference
Slope = function(t, mixedFunctions=F, nof=6, alpha=0.001){
    if(nof > NOFC){
        nof = NOFC
    }
    x = normX(t[,1],1)
    y = normX(t[,2],1)
    #print("Calculate X->Y...")
    setResolution(mindiff(y))
    #print(resolution)
    dy = defaultScore(y)
    resXtoY = 0
    if(mixedFunctions){
        resXtoY = fitWrapper(y,x,nof=nof,bestFit=findBestMixedFit)
    }else{
        resXtoY = fitWrapper(y,x,nof=nof,bestFit=findBestFit)
    }
    sseXtoY = resXtoY$s
    
    #print("Calculate Y->X...")
    setResolution(mindiff(x))
    #print(resolution)
    dx = defaultScore(x)
    resYtoX = 0
    if(mixedFunctions){
        resYtoX = fitWrapper(x,y,nof=nof,bestFit=findBestMixedFit)
    }else{
        resYtoX = fitWrapper(x,y,nof=nof,bestFit=findBestFit)
    }
    sseYtoX = resYtoX$s
    
    dXY = sseXtoY + dx
    dYX = sseYtoX + dy
    dXtoY = dXY / (dx + dy)
    dYtoX = dYX / (dx + dy)
    
    # Get delta
    eps = dXtoY - dYtoX
    pv = 2^(-(abs(dXY - dYX)/2))
    ## if data is binary
    if(resXtoY$p == -2 | resYtoX$p == -2){
        eps = 0.0
        pv = 1.0
    }
    
    # Determine causal direction
    causd = 2
    compression = 0
    if(abs(eps) > 0.0 & pv < alpha){
        if(eps < 0){
            causd = 0
            compression = (dy - sseXtoY) / dy
        }else{
            causd = 1
            compression = (dx - sseYtoX) / dx
        }
    }
    r = list(epsilon = eps, cd = causd, p.value=pv, sc=c(dXY, dYX))
    return(r)
}
