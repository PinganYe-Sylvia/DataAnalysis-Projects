library(rugarch)
library(moments)
data("sp500ret")
Y <- sp500ret$SP500RET*100

h <- 5
n <- length(Y)-h
Yf <- ts(Y[(n+1):length(Y)], start=n+1)
Y <- ts(Y[1:n], start=1, end=n)

AR4GARCH11 <- ugarchfit(data=Y,
                        ugarchspec(variance.model=list(garchOrder=c(1,1)),
                                   mean.model=list(armaOrder=c(4,0))))
#exercise1
print(round(coef(AR4GARCH11), 3))


#exercise2
AR4GARCH11_sigma <- ts(sigma(AR4GARCH11), start=1, end=n)

plot(AR4GARCH11_sigma, 
     main = "Estimated SD series from AR(4)-GARCH(1,1) model",
     ylab = "Standard Deviation")

#exercise3a
stats_Y = c(mean(Y), sd(Y), skewness(Y), kurtosis(Y))
names(stats_Y) <- c("mean", "sd", "skewness", "kurtosis")
print(round(stats_Y, 3))

hist(Y, breaks = 40, freq = FALSE, main = "Daily Returns on SP500 (%)")
x <- seq(from=-10, to=10, length.out=100)
lines(x, dnorm(x, mean=mean(Y), sd = sd(Y)), col="red", lwd=2)
#exercise 3b
Us <- residuals(AR4GARCH11, standardize = TRUE)

stats_Us = c(mean(Us), sd(Us), skewness(Us), kurtosis(Us))
names(stats_Us) <- c("mean", "sd", "skewness", "kurtosis")
print(round(stats_Us, 3))

hist(Us, breaks = 40, freq = FALSE, 
     main = "AR(4)-GARCH(1,1) Standardised Residuals")
x <- seq(from=-10, to=5, length.out=100)
lines(x, dnorm(x, mean=mean(Us), sd = sd(Us)), col="red", lwd=2)

#exercise4
AR4GARCH11f <- ugarchforecast(AR4GARCH11, n.ahead=h)

Point <- ts(c(fitted(AR4GARCH11f)), start=n+1, end=n+h)
Sigma <- ts(c(sigma(AR4GARCH11f)), start=n+1, end=n+h)
Lower <- ts(Point-1.96*Sigma, start=n+1, end=n+h)
Upper <- ts(Point+1.96*Sigma, start=n+1, end=n+h)

AR4GARCH11Forecasts <- data.frame(
  Lower=round(Lower,3),
  Point=round(Point,3),
  Upper=round(Upper,3),
  Actual=round(Yf,3),
  Error=round(Yf-Point,3),
  Sigma=round(Sigma,3))

print(AR4GARCH11Forecasts, row.names=FALSE)

ForecastError <- Yf - Point
print(ForecastError)

RMSE <- sqrt(mean(ForecastError^2))
cat("The RMSE for the forecasts is", round(RMSE, 3), "\n")

#exercise 5
AR4GARCH11fBS <- ugarchboot(AR4GARCH11, method="Partial", 
                            n.ahead=h, n.bootpred=5000)
print(AR4GARCH11fBS@fseries)
LowerBS <- apply(AR4GARCH11fBS@fseries, 2, quantile, probs=0.025)
UpperBS <- apply(AR4GARCH11fBS@fseries, 2, quantile, probs=0.975)
MedianBS <- apply(AR4GARCH11fBS@fseries, 2, quantile, probs=0.5)

print(round(cbind(LowerBS, UpperBS, MedianBS),3))
NormalPI <- cbind(Lower, Upper, Point)
print(round(NormalPI,3))
Y_trimmed <- ts(Y[5499:length(Y)], start = 5499)
LowerBS <- ts(LowerBS, start = 5519)
UpperBS <- ts(UpperBS, start = 5519)
MedianBS <- ts(MedianBS, start = 5519)

LowerNorm <- ts(Lower, start = 5519)
UpperNorm <- ts(Upper, start = 5519)
PointNorm <- ts(Point, start = 5519)

# Generate Plot
plot(
  Y_trimmed, type = "l",
  main = "AR(4)-GARCH(1,1): normal and bootstrap intervals",
  ylab = "S&P 500 Returns",
  xlim = c(5499, 5524),
  ylim = c(-6,6)
)
abline(h = 0, lty = 2)
lines(LowerBS, col = "blue", lty = 3, lwd = 1.5)
lines(UpperBS, col = "blue", lty = 3, lwd = 1.5)
lines(MedianBS, col = "blue", lty = 1, lwd = 1.5)
lines(LowerNorm, col = "red", lty = 3, lwd = 1.5)
lines(UpperNorm, col = "red", lty = 3, lwd = 1.5)
lines(PointNorm, col = "red", lty = 1, lwd = 1.5)
points(Yf, col = "black", pch = 19, cex = 0.5)

legend(
  "bottomleft",                               
  legend = c("Bootstrap Forecast (Median)", "Bootstrap 95% Interval",
             "Normal Forecast (Mean)", "Normal 95% Interval", "Actual Values"),
  col = c("blue", "blue", "red", "red", "black"),  
  lty = c(1, 3, 1, 3, NA),                        
  lwd = c(1.5, 1.5, 1.5, 1.5, NA),                
  pch = c(NA, NA, NA, NA, 19),                    
  pt.cex = c(NA, NA, NA, NA, 0.8),                
  bty = "n"                                   
)

RMSE <- sqrt(mean(ForecastError^2))
print(RMSE)

MedianErrors <- Yf-MedianBS
RMSE_Median <- sqrt(mean(MedianErrors^2))
print(RMSE_Median)
MAE_mean <- mean(abs(AR4GARCH11Forecasts$Error))
print(MAE_mean)

MAE_median <- mean(abs(MedianErrors))
print(MAE_median)
Q_BS <- quantile(Us, probs=c(0.025,0.975))
Q_Norm <- qnorm(c(0.025,0.975), mean=mean(Us), sd=sd(Us))
print(cbind(Q_BS, Q_Norm))


