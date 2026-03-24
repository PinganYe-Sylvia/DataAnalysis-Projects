setwd("/Users/pingansylviaye/R studio timeseries/assignment3")

library(pastecs)
library(urca)
library(rugarch)
library(moments)
library(forecast)

dt <- read.csv("Google.csv")

# Ensure that R interprets the date column as date
dt$Date <- as.Date(dt$Date)

# Compute returns series
DlogP <- diff(log(dt$Google))*100

# Number of forecast periods
h <- 10

# Length of estimation sample
n <- length(DlogP)-h

# Estimation sample
Y <- ts(DlogP[1:n], start=1, end=n)
Date <- dt$Date[1:n]

# Forecast sample
Yf <- ts(DlogP[(n+1):(n+h)], start=(n+1), end=(n+h))
Datef <- dt$Date[(n+1):(n+h)]

# Take first difference of Y
DY <- diff(Y)

################################### Q1 #########################################
# Time-series plot (keep dates on x-axis)
plot(Date, Y, type="l",
     xlab="Date", ylab="Daily log return (%)",
     main="Google: Daily Log Returns")

# Histogram
hist(Y, breaks = 40, freq = FALSE, main = "Histogram of Daily Log Returns")
x <- seq(from=-10, to=10, length.out=100)
lines(x, dnorm(x, mean=mean(Y), sd = sd(Y)), col="red", lwd=2)

# Summary statistics for Y 
stats_Y = c(mean(Y), sd(Y), skewness(Y), kurtosis(Y))
names(stats_Y) <- c("mean", "sd", "skewness", "kurtosis")
print(round(stats_Y, 3))

################################### Q2 #########################################
# Make sure dates match the return series
Date_est <- Date[1:length(Y)]

# Use English weekday names
Sys.setlocale("LC_TIME", "C")

# Create weekday factor with Friday as the reference
Day <- factor(weekdays(Date_est),
              levels = c("Monday","Tuesday","Wednesday","Thursday","Friday"))
Day <- relevel(Day, ref = "Friday")

# Run regression to test day-of-week effect
eq_Dummy <- lm(Y ~ Day)
summary(eq_Dummy)

################################### Q3 #########################################
# Set the maximum AR order to check
pmax <- 20

# Create a time trend variable (same as Time_t used before)
Time_t <- time(Y)

# Create dummy variables for weekdays (Mon–Thu)
Days_mat <- model.matrix(~ Day)[, -1, drop = FALSE]
colnames(Days_mat) <- c("Mon","Tue","Wed","Thu")   # shorter column names

# Combine time trend and weekday dummies as external regressors for ARIMA
X <- cbind(Time_t = as.numeric(Time_t), Days_mat)
print(X)

#------------------------------------ a ----------------------------------------
# Create time trend and weekday dummy regressors
Time_t <- time(Y)
X <- cbind(Time_t = as.numeric(Time_t), Days_mat)

# Create empty matrices to store Ljung–Box p-values and AICc values
LBp  <- matrix(NA_real_, nrow = pmax + 1, ncol = 1,
               dimnames = list(paste0("AR", 0:pmax), "LB_p+1"))
AICc <- matrix(NA_real_, nrow = pmax + 1, ncol = 1,
               dimnames = list(paste0("AR", 0:pmax), "AICc"))

# Loop over AR orders from 0 to pmax
for (p in 0:pmax) {
  eqT <- Arima(Y, order = c(p, 0, 0), xreg = X, include.mean = FALSE)  # Fit AR(p)
  res <- residuals(eqT)                                                # Get residuals
  AICc[p+1, "AICc"]   <- eqT$aicc                                      # Save AICc value
  LBp [p+1, "LB_p+1"] <- Box.test(res, lag = p + 1, type = "Ljung-Box", fitdf = p)$p.value  # Ljung–Box test
}

cat("\n--- Ljung-Box p-values ---\n"); print(formatC(LBp,  format = "f", digits = 4))
cat("\n--- AICc values ---------\n");  print(formatC(AICc, format = "f", digits = 4))

#------------------------------------ b ----------------------------------------
set.seed(42)

# Fit AR(9) model to the difference series
ARIMA910 <- Arima(DY, order = c(9, 0, 0))
plot(ARIMA910)
round(ARIMA910$aicc, 4)

# Get AR polynomial coefficients (for stability check)
ARpploy <- c(1, -ARIMA910$coef[c("ar1", "ar2")])

# Compute inverse roots of the AR polynomial
ARpinvroots <- 1 / polyroot(ARpploy)
print(ARpinvroots)
print(round(abs(ARpinvroots), 4))

################################### Q4 #########################################
#------------------------------------ a / b ----------------------------------------
# Fit an AR(9)-GARCH(1,1) model to the return series Y
AR9GARCH11 <- ugarchfit(
  data = Y,
  spec = ugarchspec(
    variance.model = list(garchOrder = c(1, 1)),  # GARCH(1,1) variance specification
    mean.model = list(armaOrder = c(9, 0))        # AR(9) mean specification
  )
)

# Display the model estimation results
show(AR9GARCH11)

# Extract the estimated conditional standard deviation series (σ_t)
AR9GARCH11_sigma <- ts(sigma(AR9GARCH11), start = 1, end = n)
print(AR9GARCH11_sigma)

# Compute the conditional variance series (σ_t^2)
AR9GARCH11_sigma_square <- AR9GARCH11_sigma^2
print(AR9GARCH11_sigma_square)

#------------------------------------ c ----------------------------------------
# Assign real calendar dates to the conditional standard deviation series (σ_t)
AR9GARCH11_sigma <- ts(sigma(AR9GARCH11),
                       start = as.numeric(Date[1]),
                       frequency = 365)   # or use frequency = length(Y)/years if needed

# Plot σ_t against the actual dates
plot(Date, AR9GARCH11_sigma, type="l", col="blue",
     main="Estimated Conditional Standard Deviation (σ_t)",
     ylab="Standard Deviation", xlab="Date")

#------------------------------------ d ----------------------------------------
# Get standardized residuals from the AR(9)-GARCH(1,1) model
Us <- residuals(AR9GARCH11, standardize = TRUE)

# Plot histogram of standardized residuals
hist(Us, breaks = 40, freq = FALSE,
     main = "AR(9)-GARCH(1,1) Standardised Residuals",
     xlab = "Standardised Residuals")

# Add normal distribution curve for comparison
x <- seq(-6, 6, length.out = 200)
curve(dnorm(x, 0, 1), add = TRUE, lwd = 2, lty = 2, col = "red")

# Add legend showing the reference normal distribution
legend("topright",
       legend = c("N(mean(Us), sd(Us))"),
       lty = c(2,1), col = c("red"), lwd = 2, bty = "n")

# Calculate and print residual statistics (mean, SD, skewness, kurtosis)
stats_Us <- c(mean(Us), sd(Us), skewness(Us), kurtosis(Us))
names(stats_Us) <- c("mean", "sd", "skewness", "kurtosis")
print(round(stats_Us, 4))

################################### Q5 #########################################
#------------------------------------ a ----------------------------------------
# Fit an AR(9) model to the return series
AR9 <- Arima(Y, order = c(9, 0, 0))

# Generate h-step-ahead forecasts
AR9_f <- forecast(AR9, h = h)

# Extract forecast mean and 95% confidence intervals
Point <- ts(as.numeric(AR9_f$mean),  start = n + 1, end = n + h)
Lower <- ts(as.numeric(AR9_f$lower[,"95%"]), start = n + 1, end = n + h)
Upper <- ts(as.numeric(AR9_f$upper[,"95%"]), start = n + 1, end = n + h)

# Create a forecast results table with forecast date, predicted value, interval, and error
AR9_Forecasts <- data.frame(
  Forecast_Date = Datef,
  Lower = round(Lower, 3),
  Point = round(Point, 3),
  Upper = round(Upper, 3),
  Actual_Value = round(Yf, 3),
  Forecast_Error = round(Yf - Point, 3)
)

print(AR9_Forecasts, row.names = FALSE)

#------------------------------------ b ----------------------------------------
# Generate h-step-ahead forecasts from the AR(9)-GARCH(1,1) model
AR9GARCH11_f <- ugarchforecast(AR9GARCH11, n.ahead = h)

# Extract forecasted conditional mean (Point) and conditional standard deviation (Sigma)
Point <- ts(c(fitted(AR9GARCH11_f)), start = n + 1, end = n + h)
Sigma <- ts(c(sigma(AR9GARCH11_f)),  start = n + 1, end = n + h)

# Calculate 95% confidence intervals using ±1.96 * Sigma
Lower <- ts(Point - 1.96 * Sigma, start = n + 1, end = n + h)
Upper <- ts(Point + 1.96 * Sigma, start = n + 1, end = n + h)

# Create a forecast results table with forecast date, mean, interval, and errors
AR9GARCH11Forecasts <- data.frame(
  Forecast_Date = Datef,
  Lower = round(Lower, 3),
  Point = round(Point, 3),
  Upper = round(Upper, 3),
  Actual_Value = round(Yf, 3),
  Forecast_Error = round(Yf - Point, 3),
  Sigma = round(Sigma, 3)
)

print(AR9GARCH11Forecasts, row.names = FALSE)

#------------------------------------ c ----------------------------------------
# Calculate RMSE (Root Mean Squared Error) for AR(9) model
RMSE_AR9 <- sqrt(mean(AR9_Forecasts$Forecast_Error^2))
print(RMSE_AR9)

# Calculate RMSE for AR(9)-GARCH(1,1) model
RMSE_AR9GARCH11 <- sqrt(mean(AR9GARCH11Forecasts$Forecast_Error^2))
print(RMSE_AR9GARCH11)

#------------------------------------ d ----------------------------------------
# Historical series (estimation sample)
Y_trimmed <- ts(Y, start = 1, end = n)

# AR(9) forecast series aligned to start right after history
LowerAR9 <- ts(AR9_Forecasts$Lower, start = n + 1)
UpperAR9 <- ts(AR9_Forecasts$Upper, start = n + 1)
PointAR9 <- ts(AR9_Forecasts$Point, start = n + 1)

# AR(9)-GARCH(1,1) forecast series aligned the same way
LowerAR9ARCH11 <- ts(AR9GARCH11Forecasts$Lower, start = n + 1)
UpperAR9ARCH11 <- ts(AR9GARCH11Forecasts$Upper, start = n + 1)
PointAR9ARCH11 <- ts(AR9GARCH11Forecasts$Point, start = n + 1)

# Plot actual history
plot(Y_trimmed, type = "l",
     main = "AR(9) vs AR(9)-GARCH(1,1) Forecast Period",
     ylab = "Daily closing return (%)", xlab = "Time index",
     xlim = c(1970, n + h), ylim = c(-10, 10))  # use 1..n+h on x-axis
abline(h = 0, lty = 2)

# Add AR(9) forecast mean and 95% interval
lines(PointAR9, col = "blue", lwd = 1.5)
lines(LowerAR9, col = "blue", lty = 3)
lines(UpperAR9, col = "blue", lty = 3)

# Add AR(9)-GARCH(1,1) forecast mean and 95% interval
lines(PointAR9ARCH11, col = "red", lwd = 1.5)
lines(LowerAR9ARCH11, col = "red", lty = 3)
lines(UpperAR9ARCH11, col = "red", lty = 3)

# Plot actual future values
points(ts(Yf, start = n + 1), col = "black", pch = 19, cex = 0.7)

#------------------------------------ e ----------------------------------------
# Use ugarchboot() instead of ugarchforecast() for bootstrap forecasting
AR9GARCH11_fBS <- ugarchboot(AR9GARCH11, method = "Partial", n.ahead = h, 
                             n.bootpred = 5000)
print(AR9GARCH11_fBS@fseries)  # Show bootstrap forecast results

# Calculate bootstrap quantiles (2.5%, 50%, 97.5%)
LowerBS  <- apply(AR9GARCH11_fBS@fseries, 2, quantile, probs = 0.025)
MedianBS <- apply(AR9GARCH11_fBS@fseries, 2, quantile, probs = 0.5)
UpperBS  <- apply(AR9GARCH11_fBS@fseries, 2, quantile, probs = 0.975)

# Combine bootstrap forecast results into a data frame
AR9GARCH11Forecasts_BS <- data.frame(
  Forecast_Date = Datef,
  Lower_BS  = round(LowerBS, 3),
  Median_BS = round(MedianBS, 3),
  Upper_BS  = round(UpperBS, 3)
)

print(AR9GARCH11Forecasts_BS, row.names = FALSE)

#------------------------------------ f ----------------------------------------
# Convert bootstrap forecast bounds to time series
LowerBS  <- ts(AR9GARCH11Forecasts_BS$Lower_BS,  start = n + 1)
MedianBS <- ts(AR9GARCH11Forecasts_BS$Median_BS, start = n + 1)
UpperBS  <- ts(AR9GARCH11Forecasts_BS$Upper_BS,  start = n + 1)

# Plot actual data and compare Bootstrap vs AR(9)-GARCH(1,1) forecasts
plot(Y_trimmed, type = "l",
     main = "Bootstrap vs AR(9)-GARCH(1,1) Forecast Period",
     ylab = "Daily closing return (%)", xlab = "Time index",
     xlim = c(1970, n + h), ylim = c(-10, 10))
abline(h = 0, lty = 2)  # Add horizontal zero line

# Add Bootstrap forecast (median and 95% interval)
lines(MedianBS, col = "blue", lwd = 1.6)
lines(LowerBS, col = "blue", lty = 3)
lines(UpperBS, col = "blue", lty = 3)

# Add AR(9)-GARCH(1,1) forecast (mean and 95% interval)
lines(PointAR9ARCH11, col = "red",  lwd = 1.6)
lines(LowerAR9ARCH11, col = "red",  lty = 3)
lines(UpperAR9ARCH11, col = "red",  lty = 3)

# Add actual observed values
points(ts(Yf, start = n + 1), col = "black", pch = 19, cex = .7)

# Add legend for clarity
legend("bottomleft", 
       legend = c("Bootstrap Forecast (Median)", "Bootstrap 95% Interval",
                  "AR(9)-GARCH(1,1) Forecast (Mean)", "AR(9)-GARCH(1,1) 95% Interval", "Actual Data"),
       col = c("blue", "blue", "red", "red", "black"),
       lty = c(1, 3, 1, 3, NA),
       lwd = c(1.5, 1.5, 1.5, 1.5, NA),
       pch = c(NA, NA, NA, NA, 19),
       pt.cex = c(NA, NA, NA, NA, 0.8),
       bty = "n")
