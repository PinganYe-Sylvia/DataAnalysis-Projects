# ECOM30001/ECOM90001 Basic Econometrics, Semester 1, 2025
# Tutorial 
# Andy Clarke
rm(list=ls())                          # clear memory
#----------------------------------------
# set your working directory here
#setwd("F:/teaching/basic econometrics/Semester 1 2025/tutorials/tutorial 8")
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
#library(scales)
library(margins)
#------------------------------
# Question 
#----------------------------------------------
# churn = 1  if left telco. in last month, 0 otherwise
# partner = 1 if customer has a partner, 0 otherwise
# dependents = 1 if customer has dependents, 0 otherwise
# tenure: length of time a customer, in months
# monthly charges: monthly account, in dollars
# contract1 = 1  if customer on `month-to-month' contract, 0 otherwise
# contract2 =   if customer on 1-year  contract, 0 otherwise
# contract3 = 1  if customer on 2-year contract, 0 otherwise
# paperless = 1 if customer receives bills electronically, 0  otherwise
#---------------------------------------
churn <- import("tut8_churn.csv")
# Part b: Estimate model by OLS (LPM)
# Estimate model by OLS with robust variance estimator (we will
# (need this later)
#-----------------------------------
lpm <- lm(churn ~ factor(partner)  + factor(dependents) + tenure + I(tenure^2) + monthlycharges 
          + factor(contract2) + factor(contract3) + factor(paperless), data=churn)
print(summary(lpm))
wald_lpm <- waldtest(lpm)
fstat1 <- round(wald_lpm$"F"[2], digits=4)          # Sample value of F stat
pvalf1 <- round(wald_lpm$'Pr(>F)'[2], digits=4)     # p value of F test
numdf1 <- abs(wald_lpm$"Df"[2])                     # num df    
demdf1 <-df.residual(lpm)                           # dem df
# (2) Estimate model by OLS with robust standard errors
cov3 <- vcovHC(lpm, type = "HC1")                   # robust var-cov matrix
lpm_se_r <-coeftest(lpm, vcov=cov3)
print(lpm_se_r)
lpm_robust    <- sqrt(diag(cov3))                   # OLS estimates with robust standard errors
# Adjust F statistic 
wald_lpm_r <- waldtest(lpm, vcov = cov3)            # Sample F test statistic using cov3 varcov matrix
print(wald_lpm_r)
fstat2 <- round(wald_lpm_r$"F"[2], digits=4)        # Sample value of F stat
pvalf2 <- round(wald_lpm_r$'Pr(>F)'[2], digits=4)   # p value of F test
numdf2 <- abs(wald_lpm_r$"Df"[2])      
# Compare OLS and OLS with robust standard errors
stargazer(lpm, lpm, type= "html", dep.var.labels=c("Churn = 1"),
          column.labels = c( "OLS", "Robust"),
          covariate.labels=c("Intercept", 
                             "Partner",
                             "Dependents", 
                             "Tenure",
                             "Tenure squared",
                             "Monthly Charges",
                             "1 year Contract",
                             "2 year Contract",
                             "Paperless Bill"),
          se        = list(NULL, lpm_robust),
          omit.stat = "f",
          add.lines = list(c("F Statistic", fstat1, fstat2),
                           c("F p value", pvalf1, pvalf2),
                           c("F num df", numdf1, numdf2),
                           c("F dem df", demdf1,demdf1)),
          digits=4, align=TRUE,
          intercept.bottom=FALSE,
          star.cutoffs = c(0.05, 0.01, 0.001),
          out= "tut8_lpm.html")
#-------------------------------
# Part b(ii) 
# White test for heteroskedasticity (no cross product terms)
# only include squares of `continuous' variables`
#----------------------------------
bptest(lpm, ~ partner  + dependents + tenure + I(tenure^2) + monthlycharges 
       + contract2 + contract3 + paperless + I(tenure^4) 
       +  I(monthlycharges^2), data=churn)
#------------------------------------
# Part b(iii)
#------------------------------------
# Predicted Values for OLS model
churn$lpm_preds <-lpm$fitted.values
print(summary(churn$lpm_preds))
#------------------------------------------
# create dummy variables
# dummy variable if predicted values > 1
churn$lpm_preds_ones <- as.numeric(churn$lpm_preds>1)
print(summary(churn$lpm_preds_ones)) 
lpm_preds_ones_tab <- table(churn$lpm_preds_ones)
lpm_preds_ones_tab
# dummy variable if predicted values < 0
churn$lpm_preds_neg <- as.numeric(churn$lpm_preds<0)
print(summary(churn$lpm_preds_neg))
lpm_preds_ones_neg_tab <- table(churn$lpm_preds_neg)
lpm_preds_ones_neg_tab
# Histogram of Fitted Values
# Plot histogram of fitted values from the LPM
ggplot(churn, aes(lpm_preds)) +
  geom_histogram(breaks=seq(-0.30, 1.2, by=0.02),colour="black", fill = "light blue", linewidth = 0.2) +
  geom_vline(xintercept=0, colour="red", linetype="dotted", linewidth = 0.5) +
  geom_vline(xintercept=1, colour="red", linetype="dotted", linewidth = 0.5) +
  labs(x="Fitted Values (Churn)", y="Count") + 
  scale_y_continuous(breaks = round(seq(0,400, by = 50),1)) +
  scale_x_continuous(breaks = round(seq(-0.2,1.5, by = 0.2),1)) +
  theme_classic() +
  theme(axis.text=element_text(size=6), axis.title=element_text(size=6),
        axis.line = element_line(linewidth = 0.2),
        axis.ticks = element_line(linewidth = 0.2)) 
ggsave("tut8_graph1.pdf")
#-----------------------------
# Part b(v)
#-------------------------
# test quadratic term, using robust standard errors (cov3)
# two-sided t test H0: beta4=0 HA: beta4 ne  0
alpha <- 0.05
b4_lpm <- coef(lpm)[["I(tenure^2)"]]              # coefficient on tenure sq
seb4_lpm <- sqrt(cov3[5,5])                       # standard error of b4
t <- (b4_lpm-0)/seb4_lpm                          # construct t test statistic
tcr <- qt(1-alpha/2, demdf1)                      # calculate critical value
pval <- 2*(1-pt(abs(t), demdf1))                  # calculate p-value for 2 sided test
print(demdf1)                                     # print df for t test
print(b4_lpm)                                     # print estimate b4 
print(seb4_lpm)                                   # print std. error for b4
print(t)                                          # print t test statistic   
print(tcr)                                        # print t critical value
print(pval) 
#---------------------------
# Part b(vi)
#-------------------------------------
# use delta method to calculate robust std. err for the turning point
# use robust variance-covariance matrix (cov3)
# requires car package
deltaMethod(lpm, "-b3/(2*b4)", vcov= cov3, 
            parameterNames=c("b0", "b1","b2","b3","b4","b5","b6","b7","b8"))

# check how many observations above turning point (positive returns to tenure)
churn$tenure_above <- as.numeric(churn$tenure >59.9518)
table(churn$tenure_above)
#check distribution of tenure variable
summary(churn$tenure)
#---------------------------------------
# Part (c)
#--------------------------------
# Estimate model by Probit
# use glm function with Probit link function
# use factor notation to let R know which variables are indicator variables
probit <- glm(churn ~ factor(partner)  + factor(dependents) + tenure + I(tenure^2)
              + monthlycharges  + factor(contract2) + factor(contract3) 
              + factor(paperless), data=churn, family= binomial(link = "probit"))
print(summary(probit))
#---------------------------------------
# Part c(i)
#---------------------------
# Check `truth table' for Probit model
# first obtain predicted probabilities for each individual
churn$pred_prob <- predict(probit, type="response")
# Threshold = 0.5
churn$correct1 <- as.numeric(churn$pred_prob>=0.5)
truth_table1 <- data.frame(table(true=churn$churn,
                                 predicted=churn$correct1))
# Threshold = 0.6
churn$correct2 <- as.numeric(churn$pred_prob>=0.6)
truth_table2 <- data.frame(table(true=churn$churn,
                                 predicted=churn$correct2))
#-----------------------
# Part c(ii): ame for tenure
#----------------------------
# (1) marginal effects for all variables
probit_ame <- margins(probit)
print(summary(probit_ame))
#  Alternatively:
summary(margins(probit))
# margins_summary(probit)
#------------------
# Part c(ii)
#---------------------------
# ame for specific variable
summary(margins(probit,variables="tenure"))
#------------------------
# Part c(iii): Plot marginal effects at different values
#              of tenure
#------------------------
# calculate ame at specific values for tenure
# plot the marginal effects
tenurelist <- seq(0,72, by=5)
summary(margins(probit,variables="tenure", at=list(tenure=tenurelist)))
#cplot(probit, "tenure", what = "effect",xvals = tenurelist)
medata2 <- cplot(probit, "tenure", what = "effect",xvals = tenurelist, draw=FALSE)
ggplot(medata2, aes(x=xvals)) +
  geom_line(aes(y=yvals)) +
  geom_point(aes(y=yvals), size = 0.5) +
  geom_line(aes(y=upper),linetype = "dashed",linewidth = 0.1) +
  geom_line(aes(y=lower),linetype = "dashed", linewidth = 0.1) +
  geom_hline(yintercept=0, linetype= "dashed", linewidth = 0.1, color="red") + 
  labs(x = "Tenure with Provider", y = "Average Marginal Effect") +
  scale_x_continuous(breaks = round(seq(0,75, by = 5),1)) +
  scale_y_continuous(limits = c(-0.02,0.01), breaks = seq(-0.02,0.01, by = 0.005)) +
  ggtitle("Average Marginal Effect for Tenure, with 95% Confidence Intervals") +
  theme_classic() +
  theme(axis.text=element_text(size=6), axis.title=element_text(size=6),
        plot.title=element_text(hjust=0.5,size=8),
        axis.line = element_line(linewidth = 0.2),
        axis.ticks = element_line(linewidth = 0.2)) 
ggsave("tut8_tenure_me.pdf")
#----------------------------------
# Part c(iv): me for tenure at select characteristics
#----------------------------------
# evaluate marginal effects at specific values
# partner = 1
# dependents = 0
# tenure = 30
# monthlycharges = 70
# contract2 = 0
# contract3 = 0
# paperless = 1
#--------------------------------------
# save estimated coefficients
b0 <- coef(probit)[["(Intercept)"]]
print(b0)
b1 <- coef(probit)[["factor(partner)1"]]
print(b1)
b3 <- coef(probit)[["tenure"]]
print(b3)
b4 <- coef(probit)[["I(tenure^2)"]]
print(b4)
b5 <- coef(probit)[["monthlycharges"]]
print(b5)
b8 <- coef(probit)[["factor(paperless)1"]]
print(b8)
# create linear index
index1 <- b0 + b1 + (30*b3) + ( 900*b4) + (70*b5) + b8
print(index1)
me1_tenure <- dnorm(index1)*(b3 + (60*b4))
print(me1_tenure)
# short way
summary(margins(probit,variables="tenure", at=list(partner =1, dependents = 0,
                                                   tenure = 30, monthlycharges = 70, contract2 = 0,
                                                   contract3 = 0, paperless = 1)))
#-------------------------------------
# Part c(V): ame for paperless
# ame for factor variables
summary(margins(probit,variables="paperless"))
#------------------------
#----------------------------------
# Part c(vi): me for paperless at select characteristics
#----------------------------------
# evaluate marginal effects at specific values
# partner = 1 
# dependents = 0
# tenure = 30
# monthlycharges = 70
# contract2 = 0
# contract3 = 0
# we already have the index function: index1 from part (d)
# index1 <- b0 + b1 + (30*b3) + ( 900*b4) + (70*b5) + b8
print(index1)
# index 1 has paperless = 1
pr_paper1_a <- pnorm(index1)
pr_paper0_a <- pnorm(index1- b8)
me_paper_2 <- pr_paper1_a - pr_paper0_a
print(pr_paper1_a)
print(pr_paper0_a)
print(me_paper_2)
# short way
summary(margins(probit,variables="paperless", 
                at=list(partner =1, dependents = 0,
                        tenure = 30, monthlycharges = 70, contract2 = 0,
                        contract3 = 0)))
