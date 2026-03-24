#1
"Read in the retail sales data and set up the time series ,
object of quarterly log retail sales from 2000 to 2019 in the usual way. 
Set up the linear trend, trend break at GFC and quarterly dummies, 
and then the regressor matrices X1, X2 and X3 as used in the lecture. 
Also set up observation indices for an estimation sample of 
2000q1 to 2018q4 and a forecast period of 2019q1. "
getwd()
setwd("~/R studio/timeseries/week3")

library(forecast)
dt <- read.csv("RetailSales.csv")
Retail_m <- ts(dt$Total, frequency=12, 
               start=c(1982,4), end=c(2024,9))
Retail_q <- aggregate(Retail_m, nfrequency=4)
Y <- window(log(Retail_q), start=c(2000,1), 
            end=c(2019,4))
Time <- time(Y)
gfc <- 2008.5
Time_postgfc <- 1*(Time>gfc)*(Time-gfc)
QD <- seasonaldummy(Y)

# Linear trend only
X1 <- Time
# Linear trend and quarterly dummies
X2 <- cbind(Time,QD)
# Linear trend, GFC trend break and quarterly dummies
X3 <- cbind(Time, QD, Time_postgfc)

# Observation indices
t_est <- which(Time<=2018.75)
n <- length(t_est)

#2
"Set up code to estimate models with each of regressor matrices X1, X2, X3, 
each with AR models of orders. Replicate the Ljung-Box 
autocorrelation test results shown in the lecture."

pmax <- 8
LBp <- matrix(nrow=1+pmax, ncol=3)
rownames(LBp) <- paste0("AR", 0:pmax)
colnames(LBp) <- c("X1","X2","X3")

for (p in 0:pmax){
  
  # AR(p) with X1 regressors
  eqX1 <- Arima(Y[t_est], order=c(p,0,0), xreg=X1[t_est])
  LBp[p+1,1] <- checkresiduals(eqX1, plot=FALSE)$p.value
  
  # AR(p) with X2 regressors
  eqX2 <- Arima(Y[t_est], order=c(p,0,0), xreg=X2[t_est,])
  LBp[p+1,2] <- checkresiduals(eqX2, plot=FALSE)$p.value
  
  # AR(p) with X3 regressors
  eqX3 <- Arima(Y[t_est], order=c(p,0,0), xreg=X3[t_est,])
  LBp[p+1,3] <- checkresiduals(eqX3, plot=FALSE)$p.value
  
}
LBp <- round(LBp,3)
print(LBp)




#3
"Extend the preceding code to include the computations for the AICc 
for each model. Verify the preferred model according to this criterion"
pmax <- 8
LBp <- matrix(nrow=1+pmax, ncol=3)
rownames(LBp) <- paste0("AR", 0:pmax)
colnames(LBp) <- c("X1","X2","X3")

AICc <- LBp

for (p in 0:pmax){
  
  # AR(p) with X1 regressors
  eqX1 <- Arima(Y[t_est], order=c(p,0,0), xreg=X1[t_est])
  LBp[p+1,1] <- checkresiduals(eqX1, plot=FALSE)$p.value
  AICc[p+1,1] <- eqX1$aicc
  
  # AR(p) with X2 regressors
  eqX2 <- Arima(Y[t_est], order=c(p,0,0), xreg=X2[t_est,])
  LBp[p+1,2] <- checkresiduals(eqX2, plot=FALSE)$p.value
  AICc[p+1,2] <- eqX2$aicc
  
  # AR(p) with X3 regressors
  eqX3 <- Arima(Y[t_est], order=c(p,0,0), xreg=X3[t_est,])
  LBp[p+1,3] <- checkresiduals(eqX3, plot=FALSE)$p.value
  AICc[p+1,3] <- eqX3$aicc
  
}
AICc <- round(AICc,1)
print(AICc)

#4
"Extend the preceding code to produce one-step-ahead forecasts 
from each model for the observation of 2019q1. 
Compute the absolute forecast error of each forecast and
plot these against the AICc for each model. What does the plot reveal?"




pmax <- 8
LBp <- matrix(nrow=1+pmax, ncol=3)
rownames(LBp) <- paste0("AR", 0:pmax)
colnames(LBp) <- c("X1","X2","X3")

AICc <- LBp
Forecasts <- LBp

for (p in 0:pmax){
  
  # AR(p) with X1 regressors
  eqX1 <- Arima(Y[t_est], order=c(p,0,0), xreg=X1[t_est])
  LBp[p+1,1] <- checkresiduals(eqX1, plot=FALSE)$p.value
  AICc[p+1,1] <- eqX1$aicc
  Forecasts[p+1,1] <- forecast(eqX1, xreg=X1[n+1])$mean
  
  # AR(p) with X2 regressors
  eqX2 <- Arima(Y[t_est], order=c(p,0,0), xreg=X2[t_est,])
  LBp[p+1,2] <- checkresiduals(eqX2, plot=FALSE)$p.value
  AICc[p+1,2] <- eqX2$aicc
  Forecasts[p+1,2] <- forecast(eqX2, xreg=X2[n+1,,drop=FALSE])$mean
  
  # AR(p) with X3 regressors
  eqX3 <- Arima(Y[t_est], order=c(p,0,0), xreg=X3[t_est,])
  LBp[p+1,3] <- checkresiduals(eqX3, plot=FALSE)$p.value
  AICc[p+1,3] <- eqX3$aicc
  Forecasts[p+1,3] <- forecast(eqX3, xreg=X3[n+1,,drop=FALSE])$mean
  
}
ForecastErrors <- abs(Y[n+1]-Forecasts)
plot(c(AICc),c(ForecastErrors))







