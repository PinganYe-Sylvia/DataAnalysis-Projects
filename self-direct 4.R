getwd()
setwd("~/R studio/timeseries/week4")
read.csv("~/R studio/timeseries/week4/BAB3mth.csv")

dt <- read.csv("BAB3mth.csv")
Y <- ts(dt$BAB3, start=c(2010,1), end=c(2025,6), frequency=12)
Y <- window(Y, end=c(2020,12))
DY <- diff(Y)

#q1 Create a plot of the time series - is there any visual evidence of a changing mean?
plot(window(DY, end=c(2019,12)), ylab="Percent",
     main="Change in 3mth BAB interest rates")
acf(window(DY, end=c(2019,12)))
pacf(window(DY, end=c(2019,12)))

#q2 Check the residual autocorrelation for each model and use the AICc to select the appropriate valid model.
library(forecast)
t_est <- which(time(DY)<2020)
#maximum AR order and MA order
pmax <- 3
qmax <- 3

#storage for AICc value
AICc <- matrix(nrow=pmax+1, ncol=qmax+1)
rownames(AICc) <- paste0("p=",0:pmax)
colnames(AICc) <- paste0("q=",0:qmax)
#storage for LBp value
LBp <- AICc

#loop over all the combinations of AR and MA
for (p in 0:pmax){
  for (q in 0:qmax){
    
    #estimate ARMAp,q
    ARMApq <- Arima(DY[t_est], order=c(p,0,q))
    #store AICc value
    AICc[p+1,q+1] <- ARMApq$aicc
    #store LBp value
    capture.output(LBp[p+1,q+1] <- checkresiduals(ARMApq,
                                                  plot=FALSE)$p.value)
  }
}
print(round(LBp,3))
print(1*(LBp<0.05)) #if p<0.05, return 1, otherwise return 0

#three ways to find minimum AICC, remember to stop()

#use eyes to find the minimum AICc
print(AICc)

#when AICc equal to minimum, return 1
print(1*(AICc==min(AICc)))

print(which(AICc==min(AICc),arr.ind = TRUE))


#q3Compute the one-step-ahead forecast (i.e. for January 2020) from the MA(1) model.
# use R to calculate the forcast
library(forecast)
t_est <- which(time(DY)<2020)
MA1 <- Arima(DY[t_est], order=c(0,0,1))
MA1Forecast <- forecast(MA1, h=1)$mean #用 forecast() 生成 一步预测（h=1 = 预测下一个时间点，即 2020 年 1 月）。
print(MA1Forecast) #$mean 提取预测值。

#Use hand to calculate the forcast
n <- length(t_est) #sample size:length of estimation sample
U <- MA1$residuals # residuals from the model
print(MA1$coef["intercept"]+MA1$coef["ma1"]*U[n])

#q4Compute the one-step-ahead forecast (i.e. for January 2020) from the ARMA(1,1) model.
ARMA11 <- Arima(DY[t_est], order=c(1,0,1))
ARMA11Forecast <- forecast(ARMA11, h=1)$mean
print(ARMA11Forecast)
U <- ARMA11$residuals
Z <- DY[t_est]-ARMA11$coef["intercept"]
print(ARMA11$coef["intercept"]
      +ARMA11$coef["ar1"]*Z[n]
      +ARMA11$coef["ma1"]*U[n])
