## 0. Setup, libraries, functions ----
### ... Variables
args <- commandArgs(trailingOnly = T)
cancer_type <- args[1]
comparison <- args[2]
chunk_ind <- as.numeric(args[3])
available_cores <- as.numeric(args[4])
path <- here::here()

### ... Libraries
suppressPackageStartupMessages(library(parallel))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(Rediscover))
suppressPackageStartupMessages(library(arrow))
suppressPackageStartupMessages(library(dplyr))

### ... Creating specific directory
if (!file.exists(sprintf("%s/003_mutex_data/%s/mutex_chunks/mutex_pvals_%s_%s_%s",path,cancer_type,stringr::str_replace_all(comparison, ", ","-"),chunk_ind,cancer_type))){
  dir.create(sprintf("%s/003_mutex_data/%s/mutex_chunks/mutex_pvals_%s_%s_%s",path,cancer_type,stringr::str_replace_all(comparison, ", ","-"),chunk_ind,cancer_type))}

### ... Functions
### ... Negate in function
"%!in%" <- Negate("%in%")
## "Adapted" mutexAB function ----
############################################################################
## the OG mutexAB function (at dic 2024) only had nrow(II) > 0, I added   ##
## the "& nrow(II) != 1" to avoid the error when nrow(II)==1, and then    ##
## included an if that was special for nrow(II) == 1 that did not give a  ##
## dimension error                                                        ##
############################################################################
safe_which_row <- function(mat) {
  res <- which(mat == 1, arr.ind = TRUE)
  if (is.matrix(res)) {
    return(res[, 1])
  } else {
    return(res[["row"]])
  }
}

getMutexAB <- function(A, PMA = getPM(A), B, PMB = getPM(B), lower.tail = TRUE, 
                       method = "ShiftedBinomial",mixed = TRUE,
                       th = 5e-2, verbose = FALSE, parallel = FALSE,no_cores=NULL){
  
  normal <- FALSE
  if(verbose){message("checking inputs...")}
  
  if(is.null(A)){stop("not input matrix A")}
  
  if(is.null(B)){stop("not input matrix B")}
  
  if(!is(A,"matrix") & !is(A,"Matrix")){stop("input A must be a Matrix or a matrix class")}
  
  if(!is(B,"matrix") & !is(B,"Matrix")){stop("input B must be a Matrix or a matrix class")}
  
  if(nrow(A)==0 | ncol(A) == 0){stop("input A must have at least 1 row and 1 column")}
  
  if(nrow(B)==0 | ncol(B) == 0){stop("input B must have at least 1 row and 1 column")}
  
  if(max(A)>1){stop("input A must be binary")}
  
  if(max(B)>1){stop("input B must be binary")}
  
  if(!method %in% c("Exact", "RefinedNormal", "Binomial", "ShiftedBinomial")){
    stop('method must be "Exact", "RefinedNormal", "Binomial", "ShiftedBinomial"')
  }
  
  if(verbose){
    message("Building model...")
  }
  
  
  ### ... Similarity matrix between genes (genes both in columns and rows)
  ### ... For each gene, the number indicates how many patients have matching events 
  ### ... 10 genes against 10 genes, value indicates how many patients have 
  ### ... 1 in both (so, number of 11)
  Mevents <- A %*% t(B)
  Mevents <- Matrix(Mevents,sparse = FALSE)
  
  
  if(ncol(A)<3800){
    ppoisbin_method <- "DC"  
  }else{
    ppoisbin_method <- "ShiftConvolve"
  }
  
  
  ###### RefinedNormal ######
  ### ... assuming alterations follow a normal distribution.... 
  if (method == "RefinedNormal"){
    PMA_2 <- as.matrix(PMA)
    PMB_2 <- as.matrix(PMB)
    ### ... for each gene, expected number of events based on calculated probabilities.
    ### ... AKA co-occurrence probability of gene i and gene j across patients
    ### ... based on the probability matrices for all possible genes
    MeanEst <- PMA_2 %*% t(PMB_2) # expected means
    ### ... estimate of the variance (expected variance) for the co-occurrence of mutations between gene pairs.
    ### ... so based on the probability matrices and after calculating the expected means, 
    ### ... this values will indicate how much the variability of the population furthers from the expected mean. 
    varEst <- MeanEst - ( (PMA_2*PMA_2) %*% t(PMB_2*PMB_2) ) # expected variance
    ### ... higher-order interaction correction 
    ### ... similar to varEst but taking into account deeper more subtle interactions 
    gammEst <- varEst - 2*(MeanEst-varEst) + 2*((PMA_2 * PMA_2 * PMA_2) %*% t(PMB_2 * PMB_2 * PMB_2)) # 3rd order correction
    ### ... estimate of the standard deviations (expected standard deviations) for the co-occurrence of mutations between gene pairs.
    sqrtVarEst <- sqrt(varEst) # expected standard deviations
    
    
    ### ... for each pair of genes, estimate that represents how much the real 
    ### ... co-occurrence deviates from the expected co-occurrence, 
    ### ... normalized by the standard deviation. 
    kk1 <- (Mevents + 0.5 - MeanEst)/sqrtVarEst
    kk1 <- as(kk1, "Matrix")
    ### ... Matrix of third-order interaction expected variance. very low numbers indicate 
    ### ... none significant interactions and vice-versa.
    ind <- gammEst/(6 * sqrtVarEst^3)
    ind <- as(ind, "Matrix")
    
    ### ... saving to pvals variable de deviation of the real counts from the expected ones. 
    pvals <- kk1
    
    ### ... correcting the probability (~ deviation amount) assuming a normally distributed population
    ### ... and also correcting or taking into account higher-order interactions
    ### ... transforming it to a pval, right ?????
    
    ### ... if we'd look for co-occurrence
    plot(kk1@x, -log10(pnorm(kk1@x, lower.tail = FALSE) - ind@x * (1-(kk1@x)^2)*dnorm(kk1@x)))
    ### ... if we'd look for mut-ex
    plot(kk1@x, -log10(pnorm(kk1@x, lower.tail = T) - ind@x * (1-(kk1@x)^2)*dnorm(kk1@x)))
    
    if (lower.tail) {
      ppp <- pnorm(kk1@x, lower.tail = TRUE) + ind@x * (1-(kk1@x)^2)*dnorm(kk1@x)
    } else {
      ppp <- pnorm(kk1@x, lower.tail = FALSE) - ind@x * (1-(kk1@x)^2)*dnorm(kk1@x)
    }
    ### ... it can only go from 0 to 1
    ppp[ppp < 0] <- 0
    ppp[ppp > 1] <- 1
    
    pvals@x <- ppp
    
    ### ... PROBLEM :: DOES NOT WORK WELL WITH VERY LARGE OR VERY SMALL PROBABILITIES
    ### ... ALSO, GIVES PVALS HIGHER THAN 1 OR LOWER THAN 0 THAT HAVE TO BE CORRECTED.
  }
  ###### ShiftedBinomial ######
  if (method == "ShiftedBinomial"){
    PMA_2 <- as.matrix(PMA)
    PMB_2 <- as.matrix(PMB)
    ### ... for each gene, expected number of events based on calculated probabilities.
    ### ... AKA co-occurrence probability of gene i and gene j across patients
    ### ... matrix of Exp_N_11
    l1 <- PMA_2 %*% t(PMB_2) # expected means
    ### ... squared interaction probabilities
    l2 <- (PMA_2*PMA_2) %*% t(PMB_2*PMB_2)
    ### ... cubic interaction probabilities
    l3 <- (PMA_2 * PMA_2 * PMA_2) %*% t(PMB_2 * PMB_2 * PMB_2)
    ### ... l2 and l3 are interaction probabilities: probability that a mutation in A
    ### ... interacts with a mutation in B.
    ### ... l2 and l3 values will be sorted like this: 
    ### ... co-occurrence > independence > mutex. 
    ### ... however since they are squared products of values <0, l1 > l2 > l3 ALWAYS
    ### ... co-occur -> l1: 0.3, l2: 0.12, l3: 0.04
    ### ... independence -> l1: 0.3, l2; 0.09, l3: 0.027
    ### ... mutex-> l1: 0.3, l2: 0.06, l3: 0.02
    
    ### ... pstar:
    ### ... if theres co-occurrence between events, l1>l2>l3, so pstar will be 
    ### ... if theres independence between events, l1>>l2>>l3, so pstar will be 
    ### ... if there is mutual exclusivity, l1>>>l2>>>l3, so pstar will be a 
    ### ... co-occurrence > independence > mutex. 
    ### ... 0.44 > 0.3 > 0.17
    ### ... if independence, pstar = l1
    pstar <- (l2-l3)/(l1-l2) 
    
    ### ... nstar: 
    ### ... it represents how deviated the adjusted probability is from l1
    ### ... mutex > independence > co-occurrence
    ### ... 1.79 > 1 > 0.73
    ### ... if independence, nstar = 1
    nstar <- (l1 -l2)/(pstar*(1-pstar))
    
    ### ... sstar is the adjusted l1 based on pstar and nstar. 
    ### ... if independence, sstar = 0
    ### ... if co-occur, sstar<0
    ### ... if co-occur, sstar>0
    sstar <- l1 - nstar*pstar
    
    rm(l1);rm(l2);rm(l3)
    
    pvals <- Mevents
    # TODO: since the matrix is symmetric and takes a lot of time, use lower.tri
    # to compute only half of the values. Check the RefinedNormal code.
    # II <- lower.tri(pstar, diag = T)
    # ppp <- pbeta(pstar[II], pmax(Mevents[II]+1-sstar[II],0),pmax(nstar[II]-Mevents[II]+sstar[II],0), lower.tail = !lower.tail)
    ### ... pbeta will give a pvalue 
    
    ppp <- pbeta(
      ### ... q
      ### ... pstar is a vector with the interaction strengths of 2 events (from pmA and pmB)
      ### ... if independence, pstar = l1
      ### ... cooccur > l1 > mutex
      as.vector(pstar),
      ### ... alpha aka how many times an event has been successful
      ### ... +1 is a pseudocount to avoid errors, Mevents is real 11 counts,
      ### ... sstar is expected value taking into account the calculated interactions 
      ### ... (aka 0 if independence, - if co occur, + if mutex)
      ### ... pmax ensures the value is not neg (outputs 0 if its the case)
      ### ... if independence alpha = Mevents
      ### ... if cooccur alpha = Mevents
      ### ... if mutex alpha = Mevents
      as.vector(pmax(Mevents+1-sstar,0)),
      ### ... beta aka how many times an event has been a faliure
      ### ... +1 is a pseudocount to avoid errors, Mevents is real 11 counts,
      ### ...
      ### ... pmax ensures the value is not neg (outputs 0 if its the case)
      as.vector(pmax(nstar-Mevents+sstar,0)),
      lower.tail = !lower.tail)
    # Previous line equivalent to the following (round needed for pbinom) -symmetric trick not used
    # n <- round(nstar)
    # s <- round(sstar)
    # p <- ((nstar * pstar) + (sstar-s))/n
    # ppp <- pbinom(Mevents - s, n,p, lower.tail = lower.tail)
    # pvals <- pstar
    pvals@x <- ppp
    
    
    
    
    # pvals <- as(forceSymmetric(pvals, "L"),"packedMatrix")
  }
  ###### Binomial ######
  if (method == "Binomial"){
    PMA_2 <- as.matrix(PMA)
    PMB_2 <- as.matrix(PMB)
    l1 <- PMA_2 %*% t(PMB_2)
    l2 <- (PMA_2*PMA_2) %*% t(PMB_2*PMB_2)
    
    p <- l2/l1
    n <- l1 / p
    
    # II <- lower.tri(p, diag = T)
    
    ppp <- pbeta(as.vector(p),
                 as.vector(Mevents+1),
                 as.vector(pmax(n-Mevents,0)),
                 lower.tail = !lower.tail)
    
    # Previous line equivalent to the following (round needed for pbinom)
    # n <- round(n)
    # p <- A/n
    # ppp <- pbinom(Mevents, n,p, lower.tail = lower.tail)
    
    pvals <- Mevents
    pvals@x <- ppp
    
    
    
    
    # pvals <- as(forceSymmetric(pvals, "L"),"packedMatrix")
  }
  ###### exact ######
  if (method == "Exact"){
    pvals <- matrix(0, nrow = nrow(A), ncol=nrow(B))
    mixed <- FALSE
    # th <- 1.01 # Just to be sure :)
    genes_factor_A <- factor(PMA@rowExps)
    Idx_A <- as.matrix(sparseMatrix(i=as.numeric(genes_factor_A),j = 1:nrow(PMA),x = 1))
    miniPM_A <- as.matrix(PMA[match(levels(genes_factor_A),PMA@rowExps),])
    
    genes_factor_B <- factor(PMB@rowExps)
    Idx_B <- as.matrix(sparseMatrix(i=as.numeric(genes_factor_B),j = 1:nrow(PMB),x = 1))
    miniPM_B <- as.matrix(PMB[match(levels(genes_factor_B),PMB@rowExps),])
    
    llx <- expand.grid_fast(1:nrow(miniPM_A),1:nrow(miniPM_B))
    # miniPM_2 <- miniPM_A[llx[,1],]*miniPM_B[llx[,2],]
    
    if(parallel){
      if(is.null(no_cores)){
        no_cores <- detectCores(logical = FALSE) - 1          
      }
      # my_os <- get_os()
      # if(my_os=="linux" | my_os=="osx"){
      #   type_cl <- "FORK"
      # }else{
        type_cl <- "PSOCK"
      # }
      cl <- makeCluster(no_cores,type = type_cl)
      if(verbose){
        message("Creating cluster...")
      }
      # clusterExport(cl, c("Matrix","ppbinom","ppoisbin","expand.grid_fast"))
      clusterExport(cl, c("Matrix","ppbinom","ppoisbin"))
      i <- 1:nrow(llx)
      pvalue <- parLapply(cl, i, function (i, Idx_A,Idx_B,llx, miniPM_A,miniPM_B,Mevents) {
        # idx_kk <- expand.grid_fast(which(Idx_A[llx[i,1],]==1),which(Idx_B[llx[i,2],]==1))
        a <- which(Idx_A[llx[i,1],]==1)
        b <- which(Idx_B[llx[i,2],]==1)
        idx_kk <- cbind(rep(a,each=length(b)),b)
        
        # mi_pp <- miniPM_2[i,]
        mi_pp <- miniPM_A[llx[i,1],]*miniPM_B[llx[i,2],]
        
        pvals <- ppoisbin(Mevents[idx_kk], mi_pp, method = "DC", lower.tail = TRUE)
        if(any(Mevents[idx_kk]==0)){
          oox <- which(Mevents[idx_kk]==0)
          pvalue <- prod(1-mi_pp)
          if(lower.tail==FALSE){
            pvalue <- 1-pvalue
          }
          pvals[oox] <- pvalue
        }
        if(any(Mevents[idx_kk]==1)){
          oox <- which(Mevents[idx_kk]==1)
          pvalue <- prod(1-mi_pp) * (1+sum( mi_pp/(1-mi_pp)))
          if(lower.tail==FALSE){
            pvalue <- 1-pvalue
          }
          pvals[oox] <- pvalue
        }
        return(cbind(idx_kk,pvals))
        
      }, Idx_A,Idx_B,llx, miniPM_A,miniPM_B,Mevents)
      stopCluster(cl)
      pvalue <- do.call(rbind,pvalue)
      pvals[cbind(pvalue[,1],pvalue[,2])] <- pvalue[,3]
      # pvals[cbind(pvalue[,2],pvalue[,1])] <- pvalue[,3]
    }else{
      for(i in 1:nrow(llx)){
        # i <- 1
        # idx_kk <- as.matrix(expand.grid(which(Idx[llx[1,i],]==1),which(Idx[llx[2,i],]==1)))
        idx_kk <- expand.grid_fast(which(Idx_A[llx[i,1],]==1),which(Idx_B[llx[i,2],]==1))
        
        # mi_pp <- miniPM_2[i,]
        mi_pp <- miniPM_A[llx[i,1],]*miniPM_B[llx[i,2],]
        
        pvals[idx_kk] <- ppoisbin(Mevents[idx_kk], mi_pp, method = ppoisbin_method, lower.tail = lower.tail)
        if(any(Mevents[idx_kk]==0)){
          oox <- which(Mevents[idx_kk]==0)
          pvalue <- prod(1-mi_pp)
          if(lower.tail==FALSE){
            pvalue <- 1-pvalue
          }
          pvals[idx_kk][oox] <- pvalue
        }
        if(any(Mevents[idx_kk]==1)){
          oox <- which(Mevents[idx_kk]==1)
          pvalue <- prod(1-mi_pp) * (1+sum( mi_pp/(1-mi_pp)))
          if(lower.tail==FALSE){
            pvalue <- 1-pvalue
          }
          pvals[idx_kk][oox] <- pvalue
        }
        # pvals[idx_kk[,c(2,1),drop=F]] <- pvals[idx_kk] # To keep symmetry
      }
    }
    
    # diag(pvals) <- 0
  }
  ####### mixed #######
  if (mixed) {
    # message("MIXED --------------------------------")
    if(verbose){
      message("Performing exact method...")
    }
    # Mixed method: use approximation and, if the p-value is small, compute the exact p-value
    # browser()
    II <- which(pvals < th, arr.ind = TRUE)
    # message(nrow(II))
    # message(nrow(II) > 0)
    # message(nrow(II) == 1)
    # message(nrow(II) > 0 & nrow(II) != 1)
    # message("--------------------------------")
    
    ############################################################################
    ## CHANGE HERE !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!                        ##
    ## the OG mutexAB function (at dic 2024) only had nrow(II) > 0, I added   ##
    ## the "& nrow(II) != 1" to avoid the error when nrow(II)==1, and then    ##
    ## included an if that was special for nrow(II) == 1 that did not give a  ##
    ## dimension error                                                        ##
    ############################################################################
    if (nrow(II) > 0 & nrow(II) != 1){
      if(parallel) {
        if(is.null(no_cores)){
          no_cores <- detectCores(logical = FALSE) - 1
        }
        
        # my_os <- get_os()
        # if(my_os=="linux" | my_os=="osx"){
        #   type_cl <- "FORK"
        # }else{
          type_cl <- "PSOCK"
        # }
        cl <- makeCluster(no_cores,type = type_cl)
        
        if(verbose){
          message("Creating cluster...")
        }
        clusterExport(cl, c("Matrix","ppbinom","ppoisbin"))
        
        genes_factor_A <- factor(PMA@rowExps)
        Idx_A <- as.matrix(sparseMatrix(i=as.numeric(genes_factor_A),j = 1:nrow(PMA),x = 1))
        miniPM_A <- as.matrix(PMA[match(levels(genes_factor_A),PMA@rowExps),])
        
        genes_factor_B <- factor(PMB@rowExps)
        Idx_B <- as.matrix(sparseMatrix(i=as.numeric(genes_factor_B),j = 1:nrow(PMB),x = 1))
        miniPM_B <- as.matrix(PMB[match(levels(genes_factor_B),PMB@rowExps),])
        
        llx <- expand.grid_fast(1:nrow(miniPM_A),1:nrow(miniPM_B))

        # II_2 <- cbind(which(Idx_A[,II[,1]] == 1,arr.ind = T)[,1],
        #               which(Idx_B[,II[,2]] == 1,arr.ind = T)[,1])
        II_2 <- cbind(
          safe_which_row(Idx_A[, II[,1], drop=FALSE]),
          safe_which_row(Idx_B[, II[,2], drop=FALSE])
        )
        
        pos <- factor(II_2 %*% rnorm(2))
        pvals_2 <- as.matrix(pvals)
        
        i <- 1:length(levels(pos))
        p_to_ad <- parLapply(cl, i, function (i, II_2,pos,miniPM_A,miniPM_B,II,pvals_2,th,Mevents) {
          ix <- II_2[match(levels(pos)[i],pos),]
          mi_pp <- miniPM_A[ix[1],]*miniPM_B[ix[2],]
          idx_kk <- II[which(pos == levels(pos)[i]),,drop=F]
          
          # idx_kk <- idx_kk[which(pvals[idx_kk]<th),,drop=F]
          
          idx_kk <- idx_kk[which(pvals_2[idx_kk]<th),,drop=F]
          
          miskk <- Mevents[idx_kk]
          mispvalues <- vector(mode="numeric",length=length(miskk))
          # mispvalues <- ppoisbin(miskk, mi_pp, method = ppoisbin_method, lower.tail = lower.tail)
          oox_0 <- c()
          oox_1 <- c()
          if(any(Mevents[idx_kk]==0)){
            oox_0 <- which(Mevents[idx_kk]==0)
            pvalue <- prod(1-mi_pp)
            if(lower.tail==FALSE){
              pvalue <- 1-pvalue
            }
            # pvals[idx_kk][oox] <- pvalue
            mispvalues[oox_0] <- pvalue
            if(length(oox_0) == length(mispvalues)){
              return(cbind(idx_kk,mispvalues))
            }
          }
          if(any(Mevents[idx_kk]==1)){
            oox_1 <- which(Mevents[idx_kk]==1)
            pvalue <- prod(1-mi_pp) * (1+sum( mi_pp/(1-mi_pp)))
            if(lower.tail==FALSE){
              pvalue <- 1-pvalue
            }
            # pvals[idx_kk][oox] <- pvalue
            mispvalues[oox_1] <- pvalue
            if(length(oox_1) == length(mispvalues)){
              return(cbind(idx_kk,mispvalues))
            }
          }
          if(length(oox_0) > 0 | length(oox_1) > 0){
            if(length(c(oox_0,oox_1)) == length(mispvalues)){
              return(cbind(idx_kk,mispvalues))
            }else{
              mispvalues[-c(oox_0,oox_1)] <- ppoisbin(miskk[-c(oox_0,oox_1)], mi_pp, method = ppoisbin_method, lower.tail = lower.tail)
            }
          }else{
            mispvalues <- ppoisbin(miskk, mi_pp, method = ppoisbin_method, lower.tail = lower.tail)
          }
          return(cbind(idx_kk,mispvalues))
        },II_2,pos,miniPM_A,miniPM_B,II,pvals_2,th,Mevents)
        stopCluster(cl)
        p_to_ad <- do.call(rbind,p_to_ad)
        pvals[p_to_ad[,c(1,2),drop=F]] <- p_to_ad[,3]
        
      }else{
        if(normal){
          
          pair <- 1:nrow(II)
          pvalue <- sapply(pair, function (pair, II, PMA, PMB,Mevents) {
            genei <- II[pair,1]
            genej <- II[pair,2]
            pp <- PMA[genei,] * PMB[genej,]
            if(Mevents[genei,genej]==0){
              pvalue <- prod(1-pp)
              if(lower.tail==FALSE){
                pvalue <- 1-pvalue
              }
            }else if(Mevents[genei,genej]==1){
              pvalue <- prod(1-pp) * (1+sum( pp/(1-pp)))
              if(lower.tail==FALSE){
                pvalue <- 1-pvalue
              }
            }else{
              # pvalue <- ppbinom(sum(A[genei,]*B[genej,]), pp, method = "DivideFFT", lower.tail = lower.tail)
              pvalue <- ppoisbin(Mevents[genei,genej], pp, method = ppoisbin_method, lower.tail = lower.tail)
            }
            # return(pvalue)
            
          },II, PMA, PMB,Mevents)
          pvals[II] <- pvalue
          
        }else{
          genes_factor_A <- factor(PMA@rowExps)
          Idx_A <- as.matrix(sparseMatrix(i=as.numeric(genes_factor_A),j = 1:nrow(PMA),x = 1))
          miniPM_A <- as.matrix(PMA[match(levels(genes_factor_A),PMA@rowExps),])
          
          genes_factor_B <- factor(PMB@rowExps)
          Idx_B <- as.matrix(sparseMatrix(i=as.numeric(genes_factor_B),j = 1:nrow(PMB),x = 1))
          miniPM_B <- as.matrix(PMB[match(levels(genes_factor_B),PMB@rowExps),])
          
          llx <- expand.grid_fast(1:nrow(miniPM_A),1:nrow(miniPM_B))
          
          # II_2 <- cbind(which(Idx_A[,II[,1]] == 1,arr.ind = T)[,1],
          #               which(Idx_B[,II[,2]] == 1,arr.ind = T)[,1])
          
          II_2 <- cbind(
            safe_which_row(Idx_A[, II[,1], drop=FALSE]),
            safe_which_row(Idx_B[, II[,2], drop=FALSE])
          )
          
          pos <- factor(II_2 %*% rnorm(2))
          pvals_2 <- as.matrix(pvals)
          
          p_to_ad <- lapply(1:length(levels(pos)),function(i){
            ix <- II_2[match(levels(pos)[i],pos),]
            mi_pp <- miniPM_A[ix[1],]*miniPM_B[ix[2],]
            idx_kk <- II[which(pos == levels(pos)[i]),,drop=F]
            
            # idx_kk <- idx_kk[which(pvals[idx_kk]<th),,drop=F]
            
            idx_kk <- idx_kk[which(pvals_2[idx_kk]<th),,drop=F]
            
            miskk <- Mevents[idx_kk]
            mispvalues <- vector(mode="numeric",length=length(miskk))
            # mispvalues <- ppoisbin(miskk, mi_pp, method = ppoisbin_method, lower.tail = lower.tail)
            oox_0 <- c()
            oox_1 <- c()
            if(any(Mevents[idx_kk]==0)){
              oox_0 <- which(Mevents[idx_kk]==0)
              pvalue <- prod(1-mi_pp)
              if(lower.tail==FALSE){
                pvalue <- 1-pvalue
              }
              # pvals[idx_kk][oox] <- pvalue
              mispvalues[oox_0] <- pvalue
              if(length(oox_0) == length(mispvalues)){
                return(cbind(idx_kk,mispvalues))
              }
            }
            if(any(Mevents[idx_kk]==1)){
              oox_1 <- which(Mevents[idx_kk]==1)
              pvalue <- prod(1-mi_pp) * (1+sum( mi_pp/(1-mi_pp)))
              if(lower.tail==FALSE){
                pvalue <- 1-pvalue
              }
              # pvals[idx_kk][oox] <- pvalue
              mispvalues[oox_1] <- pvalue
              if(length(oox_1) == length(mispvalues)){
                return(cbind(idx_kk,mispvalues))
              }
            }
            if(length(oox_0) > 0 | length(oox_1) > 0){
              if(length(c(oox_0,oox_1)) == length(mispvalues)){
                return(cbind(idx_kk,mispvalues))
              }else{
                mispvalues[-c(oox_0,oox_1)] <- ppoisbin(miskk[-c(oox_0,oox_1)], mi_pp, method = ppoisbin_method, lower.tail = lower.tail)
              }
            }else{
              mispvalues <- ppoisbin(miskk, mi_pp, method = ppoisbin_method, lower.tail = lower.tail)
            }
            return(cbind(idx_kk,mispvalues))
          })
          
          p_to_ad <- do.call(rbind,p_to_ad)
          pvals[p_to_ad[,c(1,2),drop=F]] <- p_to_ad[,3]
        }
      }
      pvals <- as(pvals,"dgCMatrix")
    }else if(nrow(II) > 0 & nrow(II) == 1){
      if(parallel) {
        if(is.null(no_cores)){
          no_cores <- detectCores(logical = FALSE) - 1
        }
        
        # my_os <- get_os()
        # if(my_os=="linux" | my_os=="osx"){
        #   type_cl <- "FORK"
        # }else{
          type_cl <- "PSOCK"
        # }
        cl <- makeCluster(no_cores,type = type_cl)
        
        if(verbose){
          message("Creating cluster...")
        }
        clusterExport(cl, c("Matrix","ppbinom","ppoisbin"))
        
        genes_factor_A <- factor(PMA@rowExps)
        Idx_A <- as.matrix(sparseMatrix(i=as.numeric(genes_factor_A),j = 1:nrow(PMA),x = 1))
        miniPM_A <- as.matrix(PMA[match(levels(genes_factor_A),PMA@rowExps),])
        
        genes_factor_B <- factor(PMB@rowExps)
        Idx_B <- as.matrix(sparseMatrix(i=as.numeric(genes_factor_B),j = 1:nrow(PMB),x = 1))
        miniPM_B <- as.matrix(PMB[match(levels(genes_factor_B),PMB@rowExps),])
        
        llx <- expand.grid_fast(1:nrow(miniPM_A),1:nrow(miniPM_B))
        
        ### ... Previously it was this
        ### ... II_2 <- cbind(which(Idx_A[,II[,1]] == 1,arr.ind = T)[,1],
        ### ... which(Idx_B[,II[,2]] == 1,arr.ind = T)[,1])
        ### ... Giving this error: 
        ### ... Error en which(Idx_A[, II[, 1]] == 1, arr.ind = T)[, 1]: 
        ### ... número incorreto de dimensiones
        ### ... bc it tried to subset a vector [,1], so I removed it lol
        # II_2 <- cbind(which(Idx_A[,II[,1]] == 1,arr.ind = T),
        #               which(Idx_B[,II[,2]] == 1,arr.ind = T))
        II_2 <- cbind(
          safe_which_row(Idx_A[, II[,1], drop=FALSE]),
          safe_which_row(Idx_B[, II[,2], drop=FALSE])
        )
        pos <- factor(II_2 %*% rnorm(2))
        pvals_2 <- as.matrix(pvals)
        
        i <- 1:length(levels(pos))
        p_to_ad <- parLapply(cl, i, function (i, II_2,pos,miniPM_A,miniPM_B,II,pvals_2,th,Mevents) {
          ix <- II_2[match(levels(pos)[i],pos),]
          mi_pp <- miniPM_A[ix[1],]*miniPM_B[ix[2],]
          idx_kk <- II[which(pos == levels(pos)[i]),,drop=F]
          
          # idx_kk <- idx_kk[which(pvals[idx_kk]<th),,drop=F]
          
          idx_kk <- idx_kk[which(pvals_2[idx_kk]<th),,drop=F]
          
          miskk <- Mevents[idx_kk]
          mispvalues <- vector(mode="numeric",length=length(miskk))
          # mispvalues <- ppoisbin(miskk, mi_pp, method = ppoisbin_method, lower.tail = lower.tail)
          oox_0 <- c()
          oox_1 <- c()
          if(any(Mevents[idx_kk]==0)){
            oox_0 <- which(Mevents[idx_kk]==0)
            pvalue <- prod(1-mi_pp)
            if(lower.tail==FALSE){
              pvalue <- 1-pvalue
            }
            # pvals[idx_kk][oox] <- pvalue
            mispvalues[oox_0] <- pvalue
            if(length(oox_0) == length(mispvalues)){
              return(cbind(idx_kk,mispvalues))
            }
          }
          if(any(Mevents[idx_kk]==1)){
            oox_1 <- which(Mevents[idx_kk]==1)
            pvalue <- prod(1-mi_pp) * (1+sum( mi_pp/(1-mi_pp)))
            if(lower.tail==FALSE){
              pvalue <- 1-pvalue
            }
            # pvals[idx_kk][oox] <- pvalue
            mispvalues[oox_1] <- pvalue
            if(length(oox_1) == length(mispvalues)){
              return(cbind(idx_kk,mispvalues))
            }
          }
          if(length(oox_0) > 0 | length(oox_1) > 0){
            if(length(c(oox_0,oox_1)) == length(mispvalues)){
              return(cbind(idx_kk,mispvalues))
            }else{
              mispvalues[-c(oox_0,oox_1)] <- ppoisbin(miskk[-c(oox_0,oox_1)], mi_pp, method = ppoisbin_method, lower.tail = lower.tail)
            }
          }else{
            mispvalues <- ppoisbin(miskk, mi_pp, method = ppoisbin_method, lower.tail = lower.tail)
          }
          return(cbind(idx_kk,mispvalues))
        },II_2,pos,miniPM_A,miniPM_B,II,pvals_2,th,Mevents)
        stopCluster(cl)
        p_to_ad <- do.call(rbind,p_to_ad)
        pvals[p_to_ad[,c(1,2),drop=F]] <- p_to_ad[,3]
        
      }else{
        if(normal){
          
          pair <- 1:nrow(II)
          pvalue <- sapply(pair, function (pair, II, PMA, PMB,Mevents) {
            genei <- II[pair,1]
            genej <- II[pair,2]
            pp <- PMA[genei,] * PMB[genej,]
            if(Mevents[genei,genej]==0){
              pvalue <- prod(1-pp)
              if(lower.tail==FALSE){
                pvalue <- 1-pvalue
              }
            }else if(Mevents[genei,genej]==1){
              pvalue <- prod(1-pp) * (1+sum( pp/(1-pp)))
              if(lower.tail==FALSE){
                pvalue <- 1-pvalue
              }
            }else{
              # pvalue <- ppbinom(sum(A[genei,]*B[genej,]), pp, method = "DivideFFT", lower.tail = lower.tail)
              pvalue <- ppoisbin(Mevents[genei,genej], pp, method = ppoisbin_method, lower.tail = lower.tail)
            }
            # return(pvalue)
            
          },II, PMA, PMB,Mevents)
          pvals[II] <- pvalue
          
        }else{
          genes_factor_A <- factor(PMA@rowExps)
          Idx_A <- as.matrix(sparseMatrix(i=as.numeric(genes_factor_A),j = 1:nrow(PMA),x = 1))
          miniPM_A <- as.matrix(PMA[match(levels(genes_factor_A),PMA@rowExps),])
          
          genes_factor_B <- factor(PMB@rowExps)
          Idx_B <- as.matrix(sparseMatrix(i=as.numeric(genes_factor_B),j = 1:nrow(PMB),x = 1))
          miniPM_B <- as.matrix(PMB[match(levels(genes_factor_B),PMB@rowExps),])
          
          llx <- expand.grid_fast(1:nrow(miniPM_A),1:nrow(miniPM_B))
          
          # II_2 <- cbind(which(Idx_A[,II[,1]] == 1,arr.ind = T)[,1],
          #               which(Idx_B[,II[,2]] == 1,arr.ind = T)[,1])
          
          II_2 <- cbind(
            safe_which_row(Idx_A[, II[,1], drop=FALSE]),
            safe_which_row(Idx_B[, II[,2], drop=FALSE])
          )
          
          pos <- factor(II_2 %*% rnorm(2))
          pvals_2 <- as.matrix(pvals)
          
          p_to_ad <- lapply(1:length(levels(pos)),function(i){
            ix <- II_2[match(levels(pos)[i],pos),]
            mi_pp <- miniPM_A[ix[1],]*miniPM_B[ix[2],]
            idx_kk <- II[which(pos == levels(pos)[i]),,drop=F]
            
            # idx_kk <- idx_kk[which(pvals[idx_kk]<th),,drop=F]
            
            idx_kk <- idx_kk[which(pvals_2[idx_kk]<th),,drop=F]
            
            miskk <- Mevents[idx_kk]
            mispvalues <- vector(mode="numeric",length=length(miskk))
            # mispvalues <- ppoisbin(miskk, mi_pp, method = ppoisbin_method, lower.tail = lower.tail)
            oox_0 <- c()
            oox_1 <- c()
            if(any(Mevents[idx_kk]==0)){
              oox_0 <- which(Mevents[idx_kk]==0)
              pvalue <- prod(1-mi_pp)
              if(lower.tail==FALSE){
                pvalue <- 1-pvalue
              }
              # pvals[idx_kk][oox] <- pvalue
              mispvalues[oox_0] <- pvalue
              if(length(oox_0) == length(mispvalues)){
                return(cbind(idx_kk,mispvalues))
              }
            }
            if(any(Mevents[idx_kk]==1)){
              oox_1 <- which(Mevents[idx_kk]==1)
              pvalue <- prod(1-mi_pp) * (1+sum( mi_pp/(1-mi_pp)))
              if(lower.tail==FALSE){
                pvalue <- 1-pvalue
              }
              # pvals[idx_kk][oox] <- pvalue
              mispvalues[oox_1] <- pvalue
              if(length(oox_1) == length(mispvalues)){
                return(cbind(idx_kk,mispvalues))
              }
            }
            if(length(oox_0) > 0 | length(oox_1) > 0){
              if(length(c(oox_0,oox_1)) == length(mispvalues)){
                return(cbind(idx_kk,mispvalues))
              }else{
                mispvalues[-c(oox_0,oox_1)] <- ppoisbin(miskk[-c(oox_0,oox_1)], mi_pp, method = ppoisbin_method, lower.tail = lower.tail)
              }
            }else{
              mispvalues <- ppoisbin(miskk, mi_pp, method = ppoisbin_method, lower.tail = lower.tail)
            }
            return(cbind(idx_kk,mispvalues))
          })
          
          p_to_ad <- do.call(rbind,p_to_ad)
          pvals[p_to_ad[,c(1,2),drop=F]] <- p_to_ad[,3]
        }
      }
      pvals <- as(pvals,"dgCMatrix")
      
    }
  }
  
  # pvals <- as(pvals, "packedMatrix")
  return(pvals)
}

## Function needed for adapted mutexAB to work properly ----
# taken from https://www.r-bloggers.com/2015/06/identifying-the-os-from-r/
#' @rdname InternalFunctions 
get_os <- function(){
  sysinf <- Sys.info()
  if (!is.null(sysinf)){
    os <- sysinf['sysname']
    if (os == 'Darwin')
      os <- "osx"
  } else { ## mystery machine
    os <- .Platform$OS.type
    if (grepl("^darwin", R.version$os))
      os <- "osx"
    if (grepl("linux-gnu", R.version$os))
      os <- "linux"
  }
  tolower(os)
}
### ... And another:
#' @rdname InternalFunctions 
expand.grid_fast <- function(a,b){
  cbind(
    rep(a,each=length(b))
    ,
    # rep(b,length(a))
    b
  )
}





## 1. Loading data ----
clean_matrix_list <- readRDS(sprintf("%s/003_mutex_data/%s/all_clean_matrices_%s.rds",path,cancer_type,cancer_type))
pm_list <- readRDS(sprintf("%s/003_mutex_data/%s/all_probability_matrices_%s.rds",path,cancer_type,cancer_type))
CRG_list <- read.csv(sprintf("%s/002_input_data/datafiles/crgs/CRGs_dec22.csv",path))
if(cancer_type == "GIAC-PANCAN"){
  combinations <- readRDS(sprintf("%s/003_mutex_data/mutex_combinations.rds",path))
}else{
  combinations <- readRDS(sprintf("%s/003_mutex_data/%s/mutex_combinations.rds",path,cancer_type))
}
possible_pairs <- arrow_table(read_parquet(sprintf("%s/003_mutex_data/%s/possible-pairs_%s.parquet",path,cancer_type,cancer_type)))





## 2. Preparing data ----
combinations <- combinations[combinations$Set == comparison & combinations$subblock_id == chunk_ind,]
crg_genes <- CRG_list$ensembl_gene_id





## 3. Modifying data ----
big_start <- Sys.time()
cat("\n ENTERING LOOP\n")
loop_start <- Sys.time()
if(chunk_ind==6){
  start <- 4
}else{
  start <- 1
}
pval_tables <- pbapply::pblapply(start:nrow(combinations),function(comb_ind){

  cat("------------------------\n")
  cat("comparison: ",comparison, ", CHUNK: ",chunk_ind,"of 15","\n")
  cat("Sub-Test: ",comb_ind,"\n")
  cat("------------------------\n")
  gc()

  comb <- combinations[comb_ind,]
  
  a <- comb$Var1_m
  b <- comb$Var2_m
  
  a_mat <- clean_matrix_list[[a]]
  b_mat <- clean_matrix_list[[b]]
  
  patients <- intersect(colnames(a_mat),colnames(b_mat))
  
  crg_idx <- match(crg_genes, rownames(a_mat), nomatch = 0)
  crg_idx <- crg_idx[crg_idx > 0]
  
  a_crg_mat <- a_mat[crg_idx, patients, drop = FALSE]
  a_crg_pm <- pm_list[[a]][crg_idx, match(patients, colnames(a_mat))]
  
  b_ov_mat <- b_mat[, patients, drop = FALSE]
  b_ov_pm <- pm_list[[b]][1:nrow(b_mat), match(patients, colnames(b_mat))]

  if (!all(dim(a_crg_mat) == dim(a_crg_pm))) stop("\nCRG matrix mismatch.")
  if (!all(dim(b_ov_mat) == dim(b_ov_pm))) stop("\nGene matrix mismatch.")
  
  
  gc()
  ### ... Running mutEx ----
  mutex <- getMutexAB(
    A = a_crg_mat, PMA = a_crg_pm,
    B = b_ov_mat, PMB = b_ov_pm,
    method = "ShiftedBinomial",
    mixed = T,
    th = 0.05,
    parallel = FALSE,
    # parallel = TRUE,
    # no_cores = available_cores
    )
  gc()
  cat(length(slotNames(mutex)))
  cat(slotNames(mutex))
  if (length(slotNames(mutex)) == 4) {
    mutex_df <- data.table::melt(
      as.data.table(as.matrix(mutex), keep.rownames = "CRG"),
      id.vars = "CRG",
      variable.name = "Gene",
      value.name = comb$Comparison)
  } else if (length(slotNames(mutex)) == 6) {
    mutex_df <- as.data.table(summary(mutex))
    setnames(mutex_df, old = names(mutex_df), new = c("CRG", "Gene", comb$Comparison))
    mutex_df[, CRG := rownames(a_crg_mat)[CRG]]
    mutex_df[, Gene := rownames(b_ov_mat)[Gene]]
  }
  mutex_df <- arrow_table(mutex_df)
  rm(mutex,a_crg_mat,a_crg_pm,b_ov_mat,b_ov_pm)
  gc()
  pval_table <- left_join(possible_pairs,mutex_df)
  
  gc()
  print(pval_table)
  return(pval_table)
})
gc()
loop_end <- Sys.time()
cat("Mutex loop time")
cat(loop_end - loop_start)
cat("\n")

merged_pval_tables <- Reduce(left_join,pval_tables)
rm(pval_tables)
gc()





## 4. Saving data ----
pq_start <- Sys.time()
write_dataset(
  merged_pval_tables,
  path =  sprintf("%s/003_mutex_data/%s/mutex_chunks/mutex_pvals_%s_%s_%s",
                  path,cancer_type,stringr::str_replace_all(comparison, ", ","-"),chunk_ind,cancer_type),
  partitioning = "Chunk",
  compression="snappy",
  format = "parquet")
gc()
pq_end <- Sys.time()
cat("Writing parquet time")
cat(pq_end - pq_start)