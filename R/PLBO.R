#' PLBO
#'
#' @param f 
#' @param p 
#' @param n_min 
#' @param n_init 
#' @param p_sub 
#' @param batch 
#' @param N 
#' @param p0 
#'
#' @return
#' @export
#'
#' @examples

PLBO <- function(f,
                 p, 
                 n_min=3,
                 n_init=150,
                 p_sub=100, 
                 batch = 50,
                 N = 100000,
                 p0=30
                 ){
  
  
  sample_weights <- rep(1, p)
  cand <- max(5000, 50*p_sub)
  
  length_init <- 0.4
  length_min <- length_init/8 #0.00625 *4 #1/2^7
  length_max <- 1.2
  
  Xinit <- lhs::maximinLHS(n_init, p)
  X <- Xinit[rep(1:n_init, n_min),]
  
  y <- f(X)
  startmin <- max(y)
  
  options(dplyr.summarise.inform = FALSE)
  globalfail <- 0 

  turbores <- matrix(c(0, mean(y)) ,ncol=2)
  
  while (nrow(X) < N & p_sub > p0) {
    L <- length_init
    success <- 0
    fail <- 0
    
    colnames(X) <- c(paste0("x", 1:p))
    # colnames(y) <- "y"
    cur_X <- cbind(data.frame(X), data.frame(y))
    cur_X <- cur_X %>%
      dplyr::group_by(.dots = colnames(X)) %>%
      dplyr::summarise(sample.mean = mean(y),
                       sample.sd = sd(y)/sqrt(dplyr::n()),
      ) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(UB = sample.mean + qnorm(beta)*sample.sd) %>%
      top_n(1, dplyr::desc(UB)) %>% 
      select(-c(sample.mean, sample.sd, UB)) %>%
      as.matrix()
    
    curmin_X <- X[sapply(1:nrow(X), function(x) all(X[x,] == cur_X)), ]
    curmin_y <- y[sapply(1:nrow(X), function(x) all(X[x,] == cur_X))]
    
    # cur_X <- matrix(X[which.min(y),], nrow = 1)
    
    cur_X <- cur_X[rep(1, n_init),]
    
    ids <- sort(sample(1:p, p_sub, prob = sample_weights))
    
    sample_weights[ids] <- 0
    
    add <- rbind(
      centre_design(lhs::maximinLHS(n_init-1, p_sub), matrix(cur_X[1,ids], nrow=1), L = L),
      matrix(cur_X[1,ids], nrow=1)
    )
    
    for (cl in 1:p_sub) {
      cur_X[1:n_init,ids[cl]] <- add[,cl]
    }
    
    cur_X <- cur_X[rep(1:n_init, n_min),]
    cur_y <- f(cur_X)
    
    cur_X <- rbind(cur_X, curmin_X)
    cur_y <- c(cur_y, curmin_y)
    
    X <- rbind(X, cur_X)
    y <- c(y, cur_y)
    
    colnames(cur_X) <- c(paste0("x", 1:p))
    # colnames(y) <- "y"
    design <- cbind(data.frame(cur_X), data.frame(cur_y))
    design <- design %>%
      dplyr::group_by(.dots = colnames(cur_X)) %>%
      dplyr::summarise(sample.mean = mean(cur_y),
                       sample.sd = sd(cur_y)/sqrt(dplyr::n()),
                       n = dplyr::n()
      ) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(UB = sample.mean + qnorm(beta)*sample.sd) 
    
    curmin <- min(design$UB)
    startmin <- min(startmin, curmin)
    print(paste0("(", nrow(X),"/",N, ") Starting at ", curmin))
    
    while(L >= length_min & nrow(X) < N) {
      
      new <- create_candidates_torch(X = as.matrix(design[, ids]), y = design$sample.mean, L = L, cand = cand, batch = batch, min_size =  400)
      cur_Xnew <- cur_X[rep(1, batch),]
      for (cl in 1:p_sub) {
        cur_Xnew[,ids[cl]] <- new$X[,cl]
      }
      
      cur_Xnew <- cur_Xnew[rep(1:batch, n_min),]
      
      y_new <- f(cur_Xnew)
      
      colnames(cur_Xnew) <- c(paste0("x", 1:p))
      # colnames(y) <- "y"
      design_new <- cbind(data.frame(cur_Xnew), data.frame(y_new))
      design_new <- design_new %>%
        dplyr::group_by(.dots = colnames(cur_Xnew)) %>%
        dplyr::summarise(sample.mean = mean(y_new),
                         sample.sd = sd(y_new)/sqrt(dplyr::n())) %>%
        dplyr::ungroup()
      
      X_rep <- ESMultiTask::OCBA(design_new, ra = batch)$X
      y_rep <- f(X_rep)
      
      cur_Xnew <- rbind(cur_Xnew, X_rep)
      y_new <- c(y_new, y_rep)
      
      cur_X <- rbind(cur_X, cur_Xnew)
      X <- rbind(X, cur_Xnew)
      cur_y <- c(cur_y, y_new)
      y <- c(y, y_new)
      
      design <- cbind(data.frame(cur_X), data.frame(cur_y))
      design <- design %>%
        dplyr::group_by(.dots = colnames(cur_X)) %>%
        dplyr::summarise(sample.mean = mean(cur_y),
                         sample.sd = sd(cur_y)/sqrt(dplyr::n())) %>%
        dplyr::ungroup() 
      
      curbest <- design %>%
        dplyr::mutate(UB = sample.mean + qnorm(beta)*sample.sd) %>%
        dplyr::top_n(1, dplyr::desc(UB))
      
      
      X_rep <- rbind(ESMultiTask::OCBA(design, ra = batch/2-n_min)$X, as.matrix(curbest[rep(1, n_min),1:p]))
      
      y_rep <- f(X_rep)
      
      cur_X <- rbind(cur_X, X_rep)
      X <- rbind(X, X_rep)
      cur_y <- c(cur_y, y_rep)
      y <- c(y, y_rep)
      
      # colnames(localx) <- paste0("x", 1:p)
      # colnames(y) <- "y"
      design <- cbind(data.frame(cur_X), data.frame(cur_y))
      design <- design %>%
        dplyr::group_by(.dots = colnames(cur_X)) %>%
        dplyr::summarise(sample.mean = mean(cur_y),
                         sample.sd = sd(cur_y)/sqrt(dplyr::n())) %>%
        dplyr::ungroup() %>%
        dplyr::mutate(UB = sample.mean + qnorm(beta)*sample.sd)
      
      
      
      
      newmin <- min(design$UB)
      # dplyr::summarise(UB = min(UB))
      
      if(newmin < curmin - 5e-03*abs(curmin)){
        print(paste0("Sucess: (", nrow(X), "/", N, ") New best solution: ", newmin))
        success <- success + 1
        fail <- 0
        curmin <- newmin
        if(success > 5){
          L <- L*2
          success <- 0
          print(paste0("(", nrow(X),"/",N, ") Increasing L to ", L))
        }
      } else{
        
        success <- 0
        fail <- fail+ 1
        if(fail > 2){
          L <- L/2
          fail <- 0 
          print(paste0("(", nrow(X),"/",N, ") Decreasing L to ", L))
        }
      }
      # 
      # curmin <- rbind(curmin, curminnew)
      # X <- rbind(X, curminnew)
      # cur_y <- c(cur_y, y_new)
      # y <- c(y, y_new)
      turbores <- rbind(turbores, c(nrow(X), curmin))
    }
    if(newmin < startmin - 1e-02*abs(startmin)){
      globalfail <- 0
      startmin <- newmin
    } else{
      globalfail <- globalfail + 1
      if(globalfail >= 1 & max(sample_weights) <= 0.25){
        n_init <- max(ceiling(n_init*0.6), 40)
        p_sub <- max(ceiling(p_sub/2), 10)
        n_min <- min(ceiling(n_min*1.5), 40)
        
        batch <- max(ceiling(batch*0.8), 20)
        sample_weights <- rep(1, p)
        cand <- max(5000, 50*p_sub)
        print(paste0("(", nrow(X),"/",N, ") Decreasing local subset p to ", p_sub))
        globalfail <- 0
      }
    }
  }
 
  colnames(X) <- c(paste0("x", 1:p))
  # colnames(y) <- "y"
  cur_best_X <- cbind(data.frame(X), data.frame(y))
  design <- cur_best_X %>%
    dplyr::group_by(.dots = colnames(X)) %>%
    dplyr::summarise(sample.mean = mean(y),
                     sample.sd = sd(y)/sqrt(dplyr::n()),
    ) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(UB = sample.mean + qnorm(beta)*sample.sd)
  
  cur_best_X <- design %>%
    top_n(1, dplyr::desc(UB)) %>% 
    select(-c(sample.mean, sample.sd, UB)) %>%
    as.matrix()
  curmin <- min(design$UB)
  batch <- 2*n_min
  
  while(nrow(X) < N){
    
    
    curmin_X <- cur_X[sapply(1:nrow(cur_X), function(x) all(cur_X[x,] == cur_best_X)), ]
    curmin_y <- cur_y[sapply(1:nrow(cur_X), function(x) all(cur_X[x,] == cur_best_X))]
    
    # cur_X <- matrix(X[which.min(y),], nrow = 1)
    
    cur_X <- cur_best_X[rep(1, n_init),]
    
    if(sum(sample_weights) < p_sub) sample_weights <- rep(1, p)
    
    ids <- sort(sample(1:p, p_sub, prob = sample_weights))
    
    sample_weights[ids] <- 0
    
    add <- rbind(
      lhs::maximinLHS(n_init-1, p_sub), 
      matrix(cur_X[1,ids], nrow=1)
    )
    
    for (cl in 1:p_sub) {
      cur_X[1:n_init,ids[cl]] <- add[,cl]
    }
    
    cur_X <- cur_X[rep(1:n_init, n_min),]
    cur_y <- f(cur_X)
    
    X <- rbind(X, cur_X)
    y <- c(y, cur_y)
    
    cur_X <- rbind(cur_X, curmin_X)
    cur_y <- c(cur_y, curmin_y)
    
    
    colnames(cur_X) <- c(paste0("x", 1:p))
    # colnames(y) <- "y"
    design <- cbind(data.frame(cur_X), data.frame(cur_y))
    design <- design %>%
      dplyr::group_by(.dots = colnames(cur_X)) %>%
      dplyr::summarise(sample.mean = mean(cur_y),
                       sample.sd = sd(cur_y)/sqrt(dplyr::n()),
                       n = dplyr::n()
      ) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(UB = sample.mean + qnorm(beta)*sample.sd) 

      
      y.mod <-(design$sample.mean-mean(design$sample.mean))/sd(design$sample.mean)
      
      
      da <- laGP::darg(d = NULL, X = lhs::randomLHS(3000, p_sub))
      ga <- laGP::garg(list(mle = TRUE, max = 0.5), y.mod)
      # laGP::deleteGPseps()
      
      GP <- laGP::newGPsep(as.matrix(design[,ids]), y.mod, d = da$start, g = ga$start, dK = TRUE)
      laGP::mleGPsep(GP, param = "both", tmin = c(da$min, ga$min), tmax = c(da$max, ga$max), ab = c(da$ab, ga$ab))$theta
      # mleGPsep(GP, param = "d", tmin = da$min, tmax = da$max, ab = da$ab, maxit = 100)
      
      
      predcur <- laGP::predGPsep(GP, as.matrix(design[,ids]), lite = TRUE)
      curminGP <- min(predcur$mean)
      
      cur_min_GP <- as.matrix(design[which.min(predcur$mean),ids]) 
      
      start <- matrix(cur_min_GP, nrow=1)
      start <- rbind(start, lhs::maximinLHS(3*p_sub-1, p_sub))
      # start <- rbind(start, as.matrix(expand.grid(c(0,1),c(0,1),c(0,1))))
      
      optim.res <- matrix(nrow = 3*p_sub, ncol = p_sub+1)
      
      for(i in 1:(3*p_sub)){
        optim.out <- optim(par = start[i,],
                           ESMultiTask::EI,
                           method = "L-BFGS-B",
                           model = GP,
                           fmin=curminGP,
                           maximisation = FALSE,
                           control = list(fnscale = -1),
                           lower = 0,
                           upper = 1)
        
        optim.res[i,] <- c(optim.out$par, optim.out$value)
      }
      
      xnew <- optim.res[which.max(optim.res[,p_sub+1]),1:p_sub]
      X_new <- matrix(cur_X[1,], nrow=1)
      X_new[1, ids] <- xnew
      # f(X_new, B = 10000)
      X_new <- X_new[rep(1, 2*n_min),]
      y_new <- f(X_new)
      
      cur_X <- rbind(cur_X, X_new)
      X <- rbind(X, X_new)
      cur_y <- c(cur_y, y_new)
      y <- c(y, y_new)
      
      colnames(cur_X) <- c(paste0("x", 1:p))
      # colnames(y) <- "y"
      design_new <- cbind(data.frame(cur_X), data.frame(cur_y))
      design_new <- design_new %>%
        dplyr::group_by(.dots = colnames(cur_X)) %>%
        dplyr::summarise(sample.mean = mean(cur_y),
                         sample.sd = sd(cur_y)/sqrt(dplyr::n())) %>%
        dplyr::ungroup()
      
      X_rep <- ESMultiTask::OCBA(design_new, ra = batch)$X
      y_rep <- f(X_rep)
      
      cur_X <- rbind(cur_X, X_rep)
      X <- rbind(X, X_rep)
      cur_y <- c(cur_y, y_rep)
      y <- c(y, y_rep)
      
      colnames(cur_X) <- c(paste0("x", 1:p))
      # colnames(y) <- "y"
      design <- cbind(data.frame(cur_X), data.frame(cur_y))
      design <- design %>%
        dplyr::group_by(.dots = colnames(cur_X)) %>%
        dplyr::summarise(sample.mean = mean(cur_y),
                         sample.sd = sd(cur_y)/sqrt(dplyr::n()),
                         n = dplyr::n()
        ) %>%
        dplyr::ungroup() %>%
        dplyr::mutate(UB = sample.mean + qnorm(beta)*sample.sd) 
    
    turbores <- rbind(turbores, c(nrow(X), min(design$sample.mean)))
    print(paste0("(", nrow(X), "/", N,") Best solution: ",min(design$sample.mean), ". p's not evaluated: ", sum(sample_weights)))
    cur_best_X <- design %>%
      top_n(1, dplyr::desc(UB)) %>% 
      select(-c(sample.mean, sample.sd,n, UB)) %>%
      as.matrix()
    # plot(c(cur_X))
    newmin <- min(design$UB)
    if(sum(sample_weights) < p_sub){
      sample_weights <- rep(1, p)
      if(newmin < curmin - 5e-03*abs(curmin)){
        curmin <- newmin
      }else{
        n_init <- max(ceiling(n_init*0.6), 15)
        p_sub <- max(ceiling(p_sub/2), 1)
        
        n_min <- min(ceiling(n_min*1.5), 40)
        
      }
    } 
    
  }
  
   
}