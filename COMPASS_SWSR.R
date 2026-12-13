
setwd("C:/Users/zhantx/OneDrive - AbbVie Inc (O365)/TZ/collaborations/_18_ASA/1_COMPASS/6_GitHub/2_ST2_5/")
n.cluster = 2

library(segmented)
library(doParallel)
library(MASS)
library(msme)
library(robustreg)
library(rpart)
library(rpart.plot)
library(glmnet)
library(dplyr)
library(splines)

#################################
one.alpha = 0.025
mu1 = 0
trt.prop = 2/4
trt.diff.mag = 0.12
n = 800
n.block.size = 40
n.block.rand = n/n.block.size 
n.cross = 5
n.block = n/n.cross
n.itt = 1
n.B = 10^3

bs.knots.cand = c(1, 1, 5, 5)
bs.degree.cand = c(1, 2, 2, 3)

n.scen = 12
table.out = matrix(NA, nrow = n.scen, ncol = 16)
table.name.out = rep(NA, n.scen)
time.start = Sys.time()

trt.diff = trt.diff.mag; sd.1 = 0.3; sd.2 = 0.3
mu.time.func = function(time){
  0.36-0.021*time+0.00065*time^2
}


set.seed(1234)

data.temp = data.frame("ind" = 1:n,
                       "time" = (0:(n-1))/(n-1)*30, 
                       "block.ind" = rep(1:n.block.rand, each = n.block.size),
                       "grp" = 1)

data.temp$grp[sort(sample(1:n, trt.prop*n))] = 2

data.temp$mu_base = mu1
data.temp$mu_base[data.temp$grp==2] = mu1+trt.diff

data.temp$mu_time = mu.time.func(data.temp$time)

data.temp$mu = data.temp$mu_base+data.temp$mu_time
data.temp$sd = sd.1
data.temp$sd[data.temp$grp==2] = sd.2

data.temp$x = rnorm(n, data.temp$mu, data.temp$sd)



## Method 6: rlm + spline + bootstrap
cust.test.func = function(data.in, method.ind){
  
  if (method.ind==1){
    out.cross = matrix(NA, nrow = length(bs.knots.cand), ncol = 5)
    for (cross.feature.itt in 1:length(bs.knots.cand)){
      bs.knots.temp.in = bs.knots.cand[cross.feature.itt]
      bs.degree.temp.in = bs.degree.cand[cross.feature.itt]
      
      for (cross.itt in 1:n.cross){
        
        cross.ind = sample(rep(1:n.cross, n/n.cross))
        
        data.cross.all = data.in
        
        rlm.fit.init = lm(x~grp+bs(ind, knots = 
                                     as.numeric(round(quantile(1:n, prob = (1:bs.knots.temp.in)/(bs.knots.temp.in+1)))),
                                   degree = bs.degree.temp.in), 
                          data = data.cross.all)
        # data.cross.all$rlm_weight = 
        #   (c(1/mean((rlm.fit.init$residuals[data.cross.all$grp==1])^2),
        #      1/mean((rlm.fit.init$residuals[data.cross.all$grp==2])^2)))
        
        data.cross.all$rlm_weight[data.cross.all$grp==1] =
          1/mean((rlm.fit.init$residuals[data.cross.all$grp==1])^2)
        data.cross.all$rlm_weight[data.cross.all$grp==2] =
          1/mean((rlm.fit.init$residuals[data.cross.all$grp==2])^2)
        
        data.cross.train = data.cross.all[!cross.ind==cross.itt, ]
        data.cross.val = data.cross.all[cross.ind==cross.itt, ]
        
        lm.2.fit = lm(x~grp+bs(ind, knots = 
                                 as.numeric(round(quantile(1:n, prob = (1:bs.knots.temp.in)/(bs.knots.temp.in+1)))),                         
                               degree = bs.degree.temp.in), 
                      data = data.cross.train, 
                      weights = rlm_weight)
        
        lm.2.pred = predict(lm.2.fit, data.cross.val, weights = rlm_weight)
        out.cross[cross.feature.itt, cross.itt] = 
          mean((lm.2.pred-data.cross.val$x)^2)
        
      }
    }
    
    ## post cross-validation
    cross.feature.final = which.min(apply(out.cross, 1 , mean))
    
    bs.knots.final = bs.knots.cand[cross.feature.final]
    bs.degree.final = bs.degree.cand[cross.feature.final]
  } else if (method.ind==2){
    bs.knots.final = 1
    bs.degree.final = 1
  } else if (method.ind==3){
    bs.knots.final = 100
    bs.degree.final = 3
  }
  
  rlm.fit.init = lm(x~grp+bs(ind, knots = 
                               as.numeric(round(quantile(1:n, prob = (1:bs.knots.final)/(bs.knots.final+1)))),                                  
                             degree = bs.degree.final), 
                    data = data.in)
  # data.in$rlm_weight = (c(1/mean((rlm.fit.init$residuals[data.in$grp==1])^2),
  #                         1/mean((rlm.fit.init$residuals[data.in$grp==2])^2)))
  
  data.in$rlm_weight[data.in$grp==1] = 
    1/mean((rlm.fit.init$residuals[data.in$grp==1])^2)
  data.in$rlm_weight[data.in$grp==2] = 
    1/mean((rlm.fit.init$residuals[data.in$grp==2])^2)
  
  lm.2.fit = lm(x~grp+bs(ind, knots = 
                           as.numeric(round(quantile(1:n, prob = (1:bs.knots.final)/(bs.knots.final+1)))),  
                         degree = bs.degree.final), 
                data = data.in, 
                weights = rlm_weight)
  
  return(as.numeric(c(1-pnorm(summary(lm.2.fit)$coefficients[2, 3]),
                      summary(lm.2.fit)$coefficients[2, 1:2])))
  
  
  
  
}

p.cust.out.1 = cust.test.func(data.in = data.temp, method.ind=1)

print(paste0("P value: ", p.cust.out.1[1]))
print(paste0("Point Estimator: ", p.cust.out.1[2])) 
 
    

















