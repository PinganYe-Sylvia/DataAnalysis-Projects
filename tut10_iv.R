# ECOM30001/ECOM90001 Basic Econometrics, Semester 1, 2025
# Tutorial 10
# Andy Clarke
rm(list=ls())                          # clear memory
#----------------------------------------
# set your working directory here
#setwd("F:/teaching/basic econometrics/Semester 1 2025/tutorials/tutorial 10")
# Method 2 using rStudioapi package
setwd(dirname(rstudioapi::getSourceEditorContext()$path))
#----------------------------------------
options(scipen=999)
library(ggplot2)
library(car)
library(stargazer)
library(sandwich)                    # for robust standard errors
library(AER)                         # IV estimator  
library(margins)
library(rio)
#--------------
# Read data file into R
tut10 <- import("tut10_iv.csv")
# lnwage	
# educ :education attainment, years	
# exper: labour market experience, years	
# expersq: experience squared	
# disadv: = 1 if live in disadvantaged region, 0 otherwise	
# city: = 1 if live in major city, 0 otherwise 
# cityl10: = 1 if live in major city 10 years, 0 otherwise 
# region1: = 1 if lived in region 1 10 years ago, 0 otherwise
# region2: = 1 if lived in region 2 10 years ago, 0 otherwise	
# region3: = 1 if lived in region 3 10 years ago, 0 otherwise	
# region4: = 1 if lived in region 4 10 years ago, 0 otherwise	
# feduc: = completed years of education of father	
# meduc: completed years of education of mother	
# near: = 1 if lived in local ares with a university nearby at age 14,
#         0 otherwise   
#----------------------------------
# cov1: robust OLS var-cov matrix, basic model
# cov2: robust OLS var-cov matrix, extended model
# cov3: robust OLS var-cov matrix for first stage
# cov4: robust IV var-cov matrix, extended model
#--------------------------------------------------
# Part a
# Estimate naive model by OLS with robust standard errors
#------------------------------------
ols1 <- lm(lnwage ~ educ + exper + I(exper^2) + disadv + city
           + city10 + region2 + region3 + region4, data=tut10)
print(summary(ols1))
demdf1 <- df.residual(ols1)  

cov1         <- vcovHC(ols1, type = "HC1")
ols1_robust <-coeftest(ols1, vcov=cov1)
print(ols1_robust)
robust_se1    <- sqrt(diag(cov1))                      # OLS estimates with robust standard errors
# Adjust F statistic 
wald_ols1_r <- waldtest(ols1, vcov = cov1)             # Sample F test statistic using cov1 var-cov matrix
print(wald_ols1_r)
fstat1 <- round(wald_ols1_r$"F"[2], digits=4)          # Sample value of F stat
pvalf1 <- round(wald_ols1_r$'Pr(>F)'[2], digits=4)     # p value of F test
numdf1 <- abs(wald_ols1_r$"Df"[2])        
# test hypothesis 
hnull_ols1 <-c("city10=0", "region2=0", "region3=0", "region4=0")
linearHypothesis(ols1, hnull_ols1, vcov = cov1, test="F")
#---------------------------------------
# Part b
# Estimate extended model by OLS with robust standard errors
ols2 <- lm(lnwage ~ educ + exper + I(exper^2) + disadv + city
           + city10 + region2 + region3 + region4 
           + meduc + feduc, data=tut10)
print(summary(ols2))
demdf2 <- df.residual(ols2)  
# Robust standard errors
# Adjust standard errors using sandwich package
cov2         <- vcovHC(ols2, type = "HC1")
ols2_robust <-coeftest(ols2, vcov=cov2)
print(ols2_robust)
robust_se2    <- sqrt(diag(cov2))                      # OLS estimates with robust standard errors
# Adjust F statistic 
wald_ols2_r <- waldtest(ols2, vcov = cov2)             # Sample F test statistic using cov2 var-cov matrix
print(wald_ols2_r)
fstat2 <- round(wald_ols2_r$"F"[2], digits=4)          # Sample value of F stat
pvalf2 <- round(wald_ols2_r$'Pr(>F)'[2], digits=4)     # p value of F test
numdf2 <- abs(wald_ols2_r$"Df"[2])   
# test hypothesis 
hnull_ols2 <-c("meduc=0", "feduc=0")
linearHypothesis(ols2, hnull_ols2, vcov = cov2, test="F")
#------------------------------------------------
# Part e: reduced form
first <- lm(educ ~ near +  exper +  I(exper^2) + disadv + city
            + city10 + region2 + region3 + region4 
            + meduc + feduc, data=tut10)
demf3 <- df.residual(first)  
print(summary(first))
# Robust standard errors
# Adjust standard errors using sandwich package
cov3 <- vcovHC(first, type = "HC1")
first_robust <- coeftest(first, vcov=cov3)
print(first_robust)
robust_se3 <- sqrt(diag(cov3))                      # OLS estimates with robust standard errors
# Adjust F statistic 
wald_first <- waldtest(first, vcov = cov3)           # Sample F test statistic using cov3 varcov matrix
print(wald_first)
fstat3 <- round(wald_first$"F"[2], digits=4)          # Sample value of F stat
pvalf3 <- round(wald_first$'Pr(>F)'[2], digits=4)     # p value of F test
numdf3 <- abs(wald_first$"Df"[2])   
hnull_first <- c("near=0")
linearHypothesis(first, hnull_first,vcov=cov3, test="F")
#------------------------
# Part f: IV estimator
iv <- ivreg(lnwage ~ educ + exper +  I(exper^2) + disadv + city
             + city10 + region2 + region3 + region4 
             + meduc + feduc |
               near +  exper + I(exper^2) + disadv + city
             + city10 + region2 + region3 + region4 +  meduc + feduc, data=tut10)
print(summary(iv))
demdf4 <- df.residual(iv)   
# Robust standard errors
# Adjust standard errors using sandwich package
cov4 <- vcovHC(iv, type = "HC1")
iv_robust <- coeftest(iv, vcov=cov4)
print(iv_robust)
robust_se4 <- sqrt(diag(cov4))                        # OLS estimates with robust standard errors
# Adjust F statistic 
wald_iv_r <- waldtest(iv, vcov = cov4, test="F")      # Sample F test statistic using cov4 varcov matrix
print(wald_iv_r)
fstat4 <- round(wald_iv_r$"F"[2], digits=4)           # Sample value of F stat
pvalf4 <- round(wald_iv_r$'Pr(>F)'[2], digits=4)      # p value of F test
numdf4 <- abs(wald_iv_r$"Df"[2])   
#------------------------------
# Part g(ii)
# one-sided t test :H0: beta1=0 HA:beta1 > 0
df_iv <- df.residual(iv)
alpha <- 0.05
b2_iv <- coef(iv)[["educ"]]            # coefficient on educ
seb2_iv <- sqrt(cov4[2,2])             # standard error of b1
df_iv <- df.residual(iv)               # degrees of freedom
t_iv <- (b2_iv-0)/seb2_iv              # construct t test statistic
tcr_iv <- qt(1-alpha, df_iv)           # calculate critical value
pval_iv <- 1-pt(t_iv,df_iv)            # calculate p-value for 1 sided test
print(b2_iv)
print(seb2_iv)
print(df_iv)
print(t_iv)
print(tcr_iv)
print(pval_iv)
#-------------------------------
# Part g(iii)
# test hypothesis 
hnull_iv <-c("meduc=0", "feduc=0")
linearHypothesis(iv, hnull_iv, vcov = cov4, test="F")
linearHypothesis(iv, hnull_iv, vcov = cov4)
# Part g(iv)
# stargazer results
# Compare OLS and IV results, robust standard errors
stargazer(ols1, ols2, iv, type = "html", dep.var.labels=c("(Log) Wage"),
          column.labels = c("Robust (White)", "Robust (White)", "Robust (White)"),
          omit = c ("Constant", "city10", "region2", "region3",
                    "region4", "meduc", "feduc"),
          covariate.labels=c("Education", "Experience", "Experience Squared",
                             "Disadvantaged Region", "City"),   
          se        = list(robust_se1, robust_se2,robust_se4),
          omit.stat = c("f","rsq", "adj.rsq"),
          add.lines = list(c("Regional Controls 10 years ago", "Yes", "Yes","Yes"),
                           c("Parental Educ. Controls", "No", "Yes","Yes"),
                          c("F Statistic", fstat1, fstat2,fstat4),
                           c("F p value", pvalf1, pvalf2,pvalf4),
                           c("F num df", numdf1, numdf2,numdf4),
                           c("F dem df", demdf1, demdf2,demdf4)),
          digits=4, align=TRUE,
          notes = c("Robust standard errors shown in parentheses"),
          star.cutoffs = c(0.05, 0.01, 0.001),
          out= "tut10_table1.html") 
#-------------------------------------------------
# Part g(vi) 
# Calculate marginal effect: experience
# use margins package
experlist <- seq(0,30, by=5)
summary(margins(iv,variables="exper", at=list(exper=experlist), vcov = cov4))
# use delta method to calculate se for the turning point
# requires car package
# Model 1
b1 <- coef(iv)[["educ"]]
b2 <- coef(iv)[["exper"]]
b3 <- coef(iv)[["I(exper^2)"]]
turn1 <- deltaMethod(iv,"-b2/(2*b3)", vcov = cov4)

est_turn1 <-turn1$"Estimate"
print(turn1)
print(est_turn1)
# check how many observations above turning point (negative returns to experience)
tut10$exper_above1 <- as.numeric(tut10$exper >est_turn1)
table(tut10$exper_above1)
print(summary(tut10$exper_above1))
print(summary(tut10$exper))

