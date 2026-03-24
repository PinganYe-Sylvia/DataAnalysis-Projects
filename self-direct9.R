
setwd("/Users/pingansylviaye/R studio timeseries/week9")
dt <- read.csv("RetailSales.csv")
Retail_m <- ts(dt$Total, start=c(1982,4), end=c(2024,9), frequency=12) 
logRetailSales <- window(log(aggregate(Retail_m, nfrequency=4)), 
                         start=c(2000,1), end=c(2019,4))
library(forecast)
# Setting up the X matrix of deterministic regressors
QD <- seasonaldummy(logRetailSales)
Time <- time(logRetailSales)
gfc <- 2008.5
Time_postgfc <- 1*(Time>gfc)*(Time-gfc)
X <- cbind(Time, Time_postgfc, QD)

# Estimation sample
Y <- window(logRetailSales, end=c(2018,4))
DY <- diff(Y, lag = 1, differences = 1)
t_est <- which(Time<2019)
n <- length(Y)

# Forecast sample
Yf <- window(logRetailSales, start=c(2019,1))
t_for <- which(Time>=2019)

#1a
eq <- Arima(Y, order=c(3,0,0), xreg=X[t_est,])
plot(eq)

#1b
# 预测
eqf <- forecast(eq, xreg = X[t_for, ])

# 提取预测点和区间
Point <- as.numeric(eqf$mean)                   # 预测值
Lower <- as.numeric(eqf$lower[ , "95%"])        # 95%下界
Upper <- as.numeric(eqf$upper[ , "95%"])        # 95%上界

# 合并到表格
forcasts <- data.frame(
  Time   = Time[t_for],
  Lower  = round(Lower, 3),
  Point  = round(Point, 3),
  Upper  = round(Upper, 3),
  Actual = Yf
)
print(forcasts)



#1c
hist(eq$residuals, breaks=16, freq=FALSE, ylim=c(0,45))
x <- seq(from=-0.03, to=0.03, length.out=50)
lines(x, dnorm(x, sd=sd(eq$residuals)), col="red", lwd=1.5)
text(x=-0.016, y=20, "Normal", col="red", cex=1.4)

#1d
eqfBS <- forecast(eq, xreg=X[t_for,], bootstrap=TRUE)
LowerBS <- eqfBS$lower[,"95%"]
UpperBS <- eqfBS$upper[,"95%"]
Forecasts_1 <- data.frame(Time = Time[t_for],
                          Lower = round(Lower, 3),
                          LowerBS = round(LowerBS, 3),
                          Point = round(Point, 3), 
                          Upper = round(Upper, 3),
                          UpperBS = round(UpperBS, 3),
                          Actual = Yf)
print(Forecasts_1)

##---------------------------- Q2 -------------------------------
# Ensure DY is defined and has no NAs

DY <- stats::na.omit(diff(Y))   # r = monthly 3M BAB rate (ts, freq = 12)

hmax  <- length(ph)
Point <- ts(rep(NA_real_, hmax), start = c(2024, 7), frequency = 12)
Lower <- ts(rep(NA_real_, hmax), start = c(2024, 7), frequency = 12)
Upper <- ts(rep(NA_real_, hmax), start = c(2024, 7), frequency = 12)

for (h in 1:hmax) {
  p0  <- ph[h]
  fit <- NULL
  
  # Try decreasing p: p0, p0-1, ..., down to h
  for (p in p0:h) {
    fixed <- c(rep(0, h - 1), rep(NA_real_, p - (h - 1)))  # length = p
    
    fit <- try(
      Arima(DY, order = c(p, 0, 0),
            fixed = fixed, include.mean = FALSE,
            method = "ML", transform.pars = TRUE),
      silent = TRUE
    )
    if (inherits(fit, "try-error")) {
      # If ML fails, fall back to CSS-ML
      fit <- try(
        Arima(DY, order = c(p, 0, 0),
              fixed = fixed, include.mean = FALSE,
              method = "CSS-ML", transform.pars = TRUE,
              optim.control = list(maxit = 2000)),
        silent = TRUE
      )
    }
    if (!inherits(fit, "try-error")) break
  }
  if (inherits(fit, "try-error")) next  # still failing → skip this horizon
  
  fh <- forecast(fit, h = h)
  Point[h] <- as.numeric(fh$mean[h])    # h-step direct forecast
  
  # Per lecture: use σ̂_h from the h-step regression for intervals
  sig_h <- sqrt(fit$sigma2)
  Lower[h] <- Point[h] - 1.96 * sig_h
  Upper[h] <- Point[h] + 1.96 * sig_h
}

# Print as a compact ts table
out_ts <- cbind(Point, Lower, Upper)
colnames(out_ts) <- c("Point", "Lower", "Upper")
print(out_ts)

