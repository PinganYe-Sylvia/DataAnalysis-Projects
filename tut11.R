# ECOM30001/ECOM90001 Basic Econometrics, Semester 1, 2025
# Tutorial 11
# Andy Clarke
rm(list=ls())                          # clear memory
#----------------------------------------
# set your working directory here
#setwd("F:/teaching/basic econometrics/Semester 1 2025/tutorials/tutorial 11")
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
library(AER)       # IV estimator
#-------------------------------------------
# Question 1
# cov4: robust OLS
# cov5: robust reduced q 
# cov6: robust reduced p
# cov7: robust IV/2SLS
#------------------------------------
# Question 1: Fulton Fish Example (2SLS)
#------------------------------------
# read data file into R
fish <- import("fultonfish.csv")
# endogenous variables : lnprice, lnquant
# exogenous variables: days of the week: {mon, tue, wed, thu}
# exogenous variable: stormy
#-----------------------------------
# Estimate demand by OLS, with robust standard errors
#----------------------------------
demand_ols <- lm(lnquan ~ lnprice + mon + tue + wed+ thu, data=fish)
print(summary(demand_ols))
demdf8 <-df.residual(demand_ols)
# Robust standard errors
# Adjust standard errors using sandwich package
cov4         <- vcovHC(demand_ols, type = "HC1")
demand_ols_se_r <-coeftest(demand_ols, vcov=cov4)
print(demand_ols_se_r)
demand_ols_robust    <- sqrt(diag(cov4))                            # OLS estimates with robust standard errors
# Adjust F statistic 
wald_demand_ols_r <- waldtest(demand_ols, vcov = cov4, test="F")    # Sample F test statistic using cov4 varcov matrix
print(wald_demand_ols_r)
fstat8 <- round(wald_demand_ols_r$"F"[2], digits=4)          # Sample value of F stat
pvalf8 <- round(wald_demand_ols_r$'Pr(>F)'[2], digits=4)     # p value of F test
numdf8 <- abs(wald_demand_ols_r$"Df"[2])    
#------------------------------------------
# Reduced Form for lnq, with robust standard errors
#---------------------------------------
reduced_lnq <- lm(lnquan ~ mon + tue + wed + thu +  stormy, data = fish)
print(summary(reduced_lnq))
demdf10 <-df.residual(reduced_lnq)
# Robust standard errors
# Adjust standard errors using sandwich package
cov5 <- vcovHC(reduced_lnq, type = "HC1")
reduced_lnq_se_r <-coeftest(reduced_lnq, vcov=cov5)
print(reduced_lnq_se_r)
reduced_lnq_robust    <- sqrt(diag(cov5))                      # OLS estimates with robust standard errors
# Adjust F statistic 
wald_reduced_lnq_r <- waldtest(reduced_lnq, vcov = cov5)       # Sample F test statistic using cov5 varcov matrix
print(wald_reduced_lnq_r)
fstat10 <- round(wald_reduced_lnq_r$"F"[2], digits=4)          # Sample value of F stat
pvalf10 <- round(wald_reduced_lnq_r$'Pr(>F)'[2], digits=4)     # p value of F test
numdf10 <- abs(wald_reduced_lnq_r$"Df"[2])    
#-----------------------------------------------
# Reduced Form for lnp, with robust standard errors
#--------------------------------------------
reduced_lnp <- lm(lnprice ~ mon + tue + wed + thu + stormy, data = fish)
print(summary(reduced_lnp))
demdf12 <-df.residual(reduced_lnp)
# Robust standard errors
# Adjust standard errors using sandwich package
cov6         <- vcovHC(reduced_lnp, type = "HC1")
reduced_lnp_se_r <-coeftest(reduced_lnp, vcov=cov6)
print(reduced_lnp_se_r)
reduced_lnp_robust    <- sqrt(diag(cov6))                      # OLS estimates with robust standard errors
# Adjust F statistic 
wald_reduced_lnp_r <- waldtest(reduced_lnp, vcov = cov6)      # Sample F test statistic using cov6 varcov matrix
print(wald_reduced_lnp_r)
fstat12 <- round(wald_reduced_lnp_r$"F"[2], digits=4)          # Sample value of F stat
pvalf12 <- round(wald_reduced_lnp_r$'Pr(>F)'[2], digits=4)     # p value of F test
numdf12 <- abs(wald_reduced_lnp_r$"Df"[2])    
#------------------------------------
stargazer(reduced_lnq,reduced_lnp, type = "html", dep.var.labels=c("(Log) Quantity", "(Log) Price"),
          covariate.labels=c("Intercept", "Monday", "Tuesday", "Wednesday", "Thursday", "Stormy"), 
          column.labels = c("(Robust)", "(Robust)"),
          se        = list(reduced_lnq_robust, reduced_lnp_robust),
          omit.stat = "f",
          add.lines = list(c("F Statistic", fstat10, fstat12),
                           c("F p value", pvalf10, pvalf12),
                           c("F num df", numdf10, numdf12),
                           c("F dem df", demdf10, demdf12)),
          digits=4, align=TRUE,
          intercept.bottom=FALSE,
          star.cutoffs = c(0.05, 0.01, 0.001),
          note = c("Robust standard errors in parentheses"),
          out= "tut11_reduced.html")
#------------------------------------
# Is Supply Equation Identified?
# Test Days of Week in reduced form for lnp
hnull_1 <- c("mon=0", "tue = 0", "wed=0", "thu=0")
linearHypothesis(reduced_lnp, hnull_1, vcov=cov6)
#---------------------------------------
# Is Demand Equation Identified?
# Test stormy in reduced form for lnp
# can do simple t-test or F test
print(summary(reduced_lnp))
hnull_2 <- c("stormy=0")
linearHypothesis(reduced_lnp, hnull_2, vcov=cov6)
#-------------------------------------
# 2SLS for Demand Equation, with robust standard errors
# lnp is endogenous
# Instrument Set: mon tue wed thu stormy
#--------------------------------------
demand_iv <- ivreg(lnquan ~ lnprice + mon + tue + wed + thu |
                     mon + tue + wed + thu  + stormy, data=fish)
print(summary(demand_iv))
demdf14 <-df.residual(demand_ols)
# Robust standard errors
# Adjust standard errors using sandwich package
cov7 <- vcovHC(demand_iv, type = "HC1")
demand_iv_se_r <-coeftest(demand_iv, vcov=cov7)
print(demand_iv_se_r)
demand_iv_robust    <- sqrt(diag(cov7))                                  # IV estimates with robust standard errors
# Adjust F statistic 
wald_demand_iv_r <- waldtest(demand_iv, vcov = cov7, test="F")           # Sample F test statistic using cov7 varcov matrix
print(wald_demand_iv_r)
fstat14 <- round(wald_demand_iv_r$"F"[2], digits=4)                      # Sample value of F stat
pvalf14 <- round(wald_demand_iv_r$'Pr(>F)'[2], digits=4)                 # p value of F test
numdf14 <- abs(wald_demand_iv_r$"Df"[2])

stargazer(demand_ols,demand_iv, type = "html", dep.var.labels=c("(Log) Quantity"),
          covariate.labels=c("Intercept", "(Log) Price", "Monday",
                             "Tuesday", "Wednesday", "Thursday"), 
          column.labels = c("(Robust)", "(Robust)"),
          se        = list(demand_ols_robust, demand_iv_robust),
          omit.stat = "f",
          add.lines = list(c("F Statistic", fstat8, fstat14),
                           c("F p value", pvalf8, pvalf14),
                           c("F num df", numdf8, numdf14),
                           c("F dem df", demdf8, demdf14)),
          digits=4, align=TRUE,
          intercept.bottom=FALSE,
          star.cutoffs = c(0.05, 0.01, 0.001),
          notes = c("Robust standard errors shown in parentheses"),
          out= "tut11_iv.html")
#------------------------------
# t-test
# OLS (Robust) results:
alpha <- 0.05
print(demand_ols_se_r)
b1_ols <- coef(demand_ols)[["lnprice"]]         # coefficient on tenure sq
seb1_ols <- sqrt(cov4[2,2])                     # standard error of b4
t_ols <- (b1_ols+1)/seb1_ols                    # construct t test statistic
tcr_ols <- qt(1-alpha/2, demdf8)                # calculate critical value
pval_ols <- 2*(1-pt(abs(t_ols), demdf8))        # calculate p-value for 2 sided test
print(demdf8)                                   # print df for t test
print(b1_ols)                                   # print estimate b4 
print(seb1_ols)                                 # print std. error for b4
print(t_ols)                                    # print t test statistic   
print(tcr_ols)                                  # print t critical value
print(pval_ols) 
# 2SLS (Robust) results:
print(demand_iv_se_r)
alpha <- 0.05
b1_iv <- coef(demand_iv)[["lnprice"]]           # coefficient on tenure sq
seb1_iv <- sqrt(cov7[2,2])                      # standard error of b4
t_iv <- (b1_iv +1)/seb1_iv                      # construct t test statistic
tcr_iv <- qt(1-alpha/2, demdf14)                # calculate critical value
pval_iv <- 2*(1-pt(abs(t_iv), demdf14))         # calculate p-value for 2 sided test
print(demdf14)                                  # print df for t test
print(b1_iv)                                    # print estimate b4 
print(seb1_iv)                                  # print std. error for b4
print(t_iv)                                     # print t test statistic   
print(tcr_iv)                                   # print t critical value
print(pval_iv) 


