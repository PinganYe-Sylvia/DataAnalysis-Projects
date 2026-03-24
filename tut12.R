# ECOM30001/ECOM90001 Basic Econometrics, Semester 1, 2025
# Tutorial 12
# Andy Clarke
rm(list=ls())                          # clear memory
#----------------------------------------
# set your working directory here
#setwd("F:/teaching/basic econometrics/Semester 1 2025/tutorials/tutorial 12")
# Method 2 using rStudioapi package
setwd(dirname(rstudioapi::getSourceEditorContext()$path))
#---------------------------------------
options(scipen=999)
library(rio)              # easily read data into R
library(ggplot2)
library(car)
library(lmtest)                      
library(sandwich) 
library(stargazer)
# New package
library(plm)      # Estimate panel data models
#----------------------
# Question: Demand for Airline Seats Linear Panel Data
#---------------------
# fare:  average fare on route i in period t (in $)
# dist:  average distance of route i, in miles
# concen: market concentration, market share of largest carrier
#         on route i at time t
# year    =1 if year=j, 0 otherwise
#----------------------------
tut12_panel <- import("tut12_panel.csv")
tut12_pd <- pdata.frame(tut12_panel, index=c("id", "year"))
pdim(tut12_pd)
#----------------------------------------------
# Part (a) and (b)
# Estimate pooled OLS model
#---------------------------
# note: required (log) distance variable already on the data frame
pool <- plm(lnfare ~ concen + lndist + lndistsq 
            + year1998 + year1999 + year2000, 
            model="pooling", data = tut12_pd )
print(summary(pool))
# wald_pool <-pwaldtest(pool)
# print(wald_pool)
wald_pool <-pwaldtest(pool, test = "F")
print(wald_pool)
fstat_ols <-round(wald_pool[[2]][1], digits=4)
pval_ols <-round(wald_pool[[4]][1], digits=4)
numdf_ols <-wald_pool[[3]][1]
demdf_ols <-wald_pool[[3]][2]
#-------------------------------------------------
# Cluster-Robust Variance Estimator
# (1) Use finite Sample: Degrees of Freedom  Adjustment
# (N/N-1)*(NT-1)/(NT-K-1)
N <- length(unique(tut12_pd$id))                   # cross section size: unique ID
print(N)
NT <- length(tut12_pd$id)                          # NT: (balanced) panel dimension
print(NT)
print(pool$df.residual)                            #NT-K-1
dfa <- (N/(N - 1)) * (NT - 1)/pool$df.residual    # df adjustment  
# display with cluster VCE and df-adjustment
pool_crse_vcov <- dfa * vcovHC(pool, type = "HC0", cluster = "group")
pool_crse_r <-coeftest(pool, vcov = pool_crse_vcov, df=Inf)
print(pool_crse_r)
# cluster-robust standard errors for pooled ols model
pool_crse <- sqrt(diag(pool_crse_vcov))
#------------------------------------------------------
# Note: pwaldtest reports chi-squared, not F by default
# wald_pool_crse <- pwaldtest(pool, vcov = pool_crse_vcov)
# print(wald_pool_crse)
wald_pool_crse <- pwaldtest(pool, vcov = pool_crse_vcov, test= "F")
print(wald_pool_crse)
fstat_ols_crse <-round(wald_pool_crse[[2]][1], digits=4)
pval_ols_crse <-round(wald_pool_crse[[4]][1], digits=4)
numdf_ols_crse <-wald_pool_crse[[3]][1]
demdf_ols_crse <-wald_pool_crse[[3]][2]
# compare OLS standard errors with cluster-robust std. errors
stargazer(pool,pool, type = "html", dep.var.labels=c("(Log) Fare"),
          column.labels = c( "Pool OLS", "Pool OLS (Cluster-Robust)"),
          covariate.labels =c("Intercept", "Market Concentration", 
                              "(Log) Distance", "(Log) Distance Squared",
                              "Year=1998", "Year=1999", "Year=2000"),
          se        = list(NULL, pool_crse),
          omit.stat = c("f","adj.rsq"),
          add.lines = list(c("F Statistic", fstat_ols, fstat_ols_crse),
                           c("F p value", pval_ols, pval_ols_crse),
                           c("F num df", numdf_ols, numdf_ols_crse),
                           c("F dem df", demdf_ols,demdf_ols_crse)),
          digits=4, align=TRUE,
          intercept.bottom=FALSE,
          star.cutoffs = c(0.05, 0.01, 0.001),
          out= "tut12_pool.html")
#-------------------------------------------
# Question  (c)(i)-(iv) 
# Estimate Fixed Effects (FE) model
#--------------------------------------
fixed_a <- plm(lnfare ~ concen + lndist + lndistsq +year1998 + year1999 + year2000, 
            model="within", data = tut12_pd )
print(summary(fixed_a))
fixed <- plm(lnfare ~ concen + year1998 + year1999 + year2000, 
             model="within", data = tut12_pd )
print(summary(fixed))
wald_fixed <-pwaldtest(fixed, test="F")
print(wald_fixed)
fstat_fixed <-round(wald_fixed[[2]][1], digits=4)
pval_fixed <-round(wald_fixed[[4]][1], digits=4)
numdf_fixed <-wald_fixed[[3]][1]
demdf_fixed <-wald_fixed[[3]][2]
#------------------------------------------
# Cluster-Robust Variance Estimator
# (1) Use finite Sample: Degrees of Freedom  Adjustment
# (N/N-1)*(NT-1)*(NT-K-1)
# display with cluster VCE and df-adjustment
fixed_crse_vcov <- dfa *vcovHC(fixed, type = "HC0", cluster = "group")
fixed_crse_r <-coeftest(fixed, vcov = fixed_crse_vcov,df= Inf)
print(fixed_crse_r)
# cluster-robust standard errors for fixed effects model
fixed_crse <- sqrt(diag(fixed_crse_vcov))
#---------------------------------------------
# Note: pwaldtest reports chi-squared, not F by default
wald_fixed_crse <- pwaldtest(fixed, vcov = fixed_crse_vcov, test= "F")
print(wald_fixed_crse)
fstat_fixed_crse <-round(wald_fixed_crse[[2]][1], digits=4)
pval_fixed_crse <-round(wald_fixed_crse[[4]][1], digits=4)
numdf_fixed_crse <-wald_fixed_crse[[3]][1]
demdf_fixed_crse <-wald_fixed_crse[[3]][2]
# compare FE estimator with cluster-robust std. errors
stargazer(fixed,fixed, type = "html", dep.var.labels=c("(Log) Fare"),
          column.labels = c( "Within", "Within (Cluster-Robust)"),
          covariate.labels =c("Market Concentration", "Year=1998", 
                              "Year=1999", "Year=2000"),
          se        = list(NULL, fixed_crse),
          omit.stat = c("f","adj.rsq"),
          add.lines = list(c("F Statistic", fstat_fixed, fstat_fixed_crse),
                           c("F p value", pval_fixed, pval_fixed_crse),
                           c("F num df", numdf_fixed, numdf_fixed_crse),
                           c("F dem df", demdf_fixed,demdf_fixed_crse)),
          digits=4, align=TRUE,
          intercept.bottom=FALSE,
          star.cutoffs = c(0.05, 0.01, 0.001),
          out= "tut12_fixed.html")
#------------------------------------------
# Which is the preferred model? 
# Do we need to include individual specific intercepts?
# Pooled OLS or Fixed Effects model?
# Ftest: unrestricted Model: Fixed Effects Model
# Ftest: restricted Model:   Pooled OLS
# So we can compare pooled OLS with FE need to
# estimate pooled OLS with only time varying X variables
# so re-estimate pooled OLS model with no distance variables.
pool1 <- plm(lnfare ~ concen + year1998 + year1999 + year2000, 
             model="pooling", data = tut12_pd )
pFtest(fixed, pool1)
#-----------------------------------------
# Question (c)(v-(vii): Random Effects (RE) Model
#------------------------------------------
random <- plm(lnfare ~ concen + lndist + lndistsq 
              + year1998 + year1999 + year2000, 
              model="random", data = tut12_pd )
print(summary(random))
wald_random <-pwaldtest(random)
print(wald_random)
chisq_random <-round(wald_random[[2]][1], digits=4)
pval_random <-round(wald_random[[4]][1], digits=4)
numdf_random <-wald_random[[3]][1]
#--------------------------------------
# Cluster-Robust Variance Estimator
# (1) Use finite Sample: Degrees of Freedom  Adjustment
# (N/N-1)*(NT-1)*(NT-K-1)
# display with cluster VCE and df-adjustment
random_crse_vcov <- dfa * vcovHC(random, type = "HC0", cluster = "group")
# report robust se with z values, not t
random_crse_r <-coeftest(random, vcov = random_crse_vcov,df= Inf)
print(random_crse_r)
# cluster-robust standard errors for random effects model
random_crse <- sqrt(diag(random_crse_vcov))
#------------------------------------------
# RE estimator is only consistent so we want a chi-squared statistic
wald_random_crse <- pwaldtest(random, vcov = random_crse_vcov)
print(wald_random_crse)
chisq_random_crse <-round(wald_random_crse[[2]][1], digits=4)
pval_random_crse <-round(wald_random_crse[[4]][1], digits=4)
numdf_random_crse <-wald_random_crse[[3]][1]
# Display additional RE parameters 
print(ercomp(random))
sigma_e_random <- round(sqrt(ercomp(random)[["sigma2"]][1]), digits=4)
print(sigma_e_random)
sigma_v_random <- round(sqrt(ercomp(random)[["sigma2"]][2]), digits=4)
print(sigma_v_random)
theta_random <- round(ercomp(random)[["theta"]], digits=4)
print(theta_random)
# compare RE estimator with cluster-robust std. errors
stargazer(random,random, type = "html", dep.var.labels=c("(Log) Fare"),
          column.labels = c( "Random", "Random (Cluster-Robust)"),
          covariate.labels =c("Intercept", "Market Concentration", 
                              "(Log) Distance", "(Log) Distance Squared",
                              "Year=1998", "Year=1999", "Year=2000"),
          se        = list(NULL, random_crse),
          omit.stat = c("f","adj.rsq"),
          add.lines = list(c("Chi-sq Statistic", chisq_random, chisq_random_crse),
                           c("Chi-sq p value", pval_random, pval_random_crse),
                           c("Chi-sq df", numdf_random, numdf_random_crse),
                           c("sigma (idiosyncratic)", sigma_e_random, sigma_e_random),
                           c("sigma (individual)", sigma_v_random, sigma_v_random),
                           c("theta", theta_random,theta_random)),
          digits=4, align=TRUE,
          intercept.bottom=FALSE,
          star.cutoffs = c(0.05, 0.01, 0.001),
          out= "tut12_random.html")
#-------------------------------------------------
#  Question 1 (b): LM test: compare random effects & pooled OLS
# Test statistic does not change with the cluster-robust estimator
# Compare to Pool OLS (including time-invariant variables)
plmtest(pool, type=c("bp"))    
#----------------------------------
# This is not asked in the tutorial
# Hausman test; Compare random effects & fixed effects
# Note:  Hausman test not defined for cluster-robust estimator
# FE results: fixed
# RE results: random
phtest(fixed, random)
#---------------------
# Question (d): Correlated Random Effects Estimation
#--------------------
# create individual specific means of X vars
tut12_pd$mconcen <- ave(tut12_pd$concen, tut12_pd$id)
# correlated random effects (CRE)
random_cre <- plm(lnfare ~ concen + lndist + lndistsq + year1998 
                  + year1999 + year2000 + mconcen, 
                  model="random", data = tut12_pd )
print(summary(random_cre))
wald_random_cre <- pwaldtest(random_cre)
print(wald_random_cre)
chisq_cre <-round(wald_random_cre[[2]][1], digits=4)
pval_cre <-round(wald_random_cre[[4]][1], digits=4)
numdf_cre <-wald_random_cre[[3]][1]
# Cluster-Robust VCOV
random_cre_crse_vcov <- dfa * vcovHC(random_cre, type = "HC0", cluster = "group")
random_cre_crse_r <-coeftest(random_cre, vcov = random_cre_crse_vcov, df= Inf)
print(random_cre_crse_r)
# cluster-robust standard errors for CRE model
random_cre_crse <- sqrt(diag(random_cre_crse_vcov))
# RE estimator is only consistent so we want a chi-squared statistic
wald_random_cre_crse <- pwaldtest(random_cre, vcov = random_cre_crse_vcov)
print(wald_random_cre_crse)
chisq_cre_crse <-round(wald_random_cre_crse[[2]][1], digits=4)
pval_cre_crse <-round(wald_random_cre_crse[[4]][1], digits=4)
numdf_cre_crse <-wald_random_cre_crse[[3]][1]

print(ercomp(random_cre))
sigma_e_random_cre <- round(sqrt(ercomp(random_cre)[["sigma2"]][1]), digits=4)
print(sigma_e_random_cre)
sigma_v_random_cre <- round(sqrt(ercomp(random_cre)[["sigma2"]][2]), digits=4)
print(sigma_v_random_cre)
theta_random_cre <- round(ercomp(random_cre)[["theta"]], digits=4)
print(theta_random_cre)
stargazer(random_cre,random_cre, type = "html", dep.var.labels=c("(Log) Fare"),
          column.labels = c( "CRE", "CRE (Cluster-Robust)"),
          covariate.labels =c("Intercept", "Market Concentration", 
                              "(Log) Distance", "(Log) Distance Squared",
                              "Year=1998", "Year=1999", "Year=2000",
                              "(Mean) Mkt. Concentr."),
          se        = list(NULL, random_cre_crse),
          omit.stat = c("f","adj.rsq"),
          add.lines = list(c("Chi-sq Statistic", chisq_cre, chisq_cre_crse),
                           c("Chi-sq value", pval_cre, pval_cre_crse),
                           c("Chi-sq df", numdf_cre, numdf_cre_crse),
                           c("sigma (idiosyncratic)", sigma_e_random, sigma_e_random),
                           c("sigma (individual)", sigma_v_random, sigma_v_random),
                           c("theta", theta_random,theta_random)),
          digits=4, align=TRUE,
          intercept.bottom=FALSE,
          star.cutoffs = c(0.05, 0.01, 0.001),
          out= "tut12_cre.html")
#-----------------------------------------------------
# two-sided t test H0: beta7=0 HA:beta7 ne  0
# should really do a z-test here since random effects
# is only consistent
alpha <- 0.05
# df_cre <- df.residual(random_cre)                 # degrees of freedom
df_cre <- (N-1)                                      # degrees of freedom
b7_cre <- coef(random_cre)[["mconcen"]]              # coefficient on mconcen
seb7_cre <- sqrt(random_cre_crse_vcov[8,8])          # standard error of b7
t <- (b7_cre-0)/seb7_cre                             # construct t test statistic
tcr <- qt(1-alpha/2, df_cre)                         # calculate critical value
pval <- 2*(1-pt(abs(t), df_cre))                     # calculate p-value for 2 sided test

z <- (b7_cre-0)/seb7_cre 
zcr <- qnorm(1-alpha/2)                             # calculate critical value
pvalz <- 2*(1-pnorm(abs(z)))

print(df_cre)                                        # print df for t test
print(b7_cre)                                        # print estimate b7 
print(seb7_cre)                                      # print std. error for b7
print(t)                                             # print t test statistic   
print(tcr)                                           # print t critical value
print(pval)    
print(z)
print(zcr)
print(pvalz)
# Using car package
hnull <-c("mconcen=0")
# Using cluster-robust
f_cre<-linearHypothesis(random_cre, hnull, vcov=random_cre_crse_vcov)
print(f_cre)
# Using ordninary standard errors
f_cre_1<-linearHypothesis(random_cre, hnull)
print(f_cre_1)




