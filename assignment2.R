setwd("~/R studio timeseries/assignment2")
# Read data and set a time series subject Y for the log of the quarterly seasonally adjusted real per capita GDP series from 1947q1 to 2019q4.------------------------------------------------------
dt <- read.csv("USRealGDPperCapita.csv")
Y <- ts(dt$RealGDPPerCap, start = c(1947,1), end = c(2019,4), frequency = 4)
P_full <- ts(dt$RealGDPPerCap, start = c(1947, 1), frequency = 4)  # <-- 新增，命名更清晰
P      <- window(P_full, end = c(2019, 4))                          # <-- 截到 2019Q4
Y      <- log(P)   

#1a
# Construct the time variable Time_t (1, 2, ..., T)
Time_t <- seq_along(Y)   
print(Time_t)

# Estimate the linear trend model: Y_t = β0 + β1 * Time_t + Z_t
fit_lin <- lm(as.numeric(Y) ~ Time_t)
print(fit_lin)

# Print regression results (coefficients, R-squared, etc.)
summary(fit_lin)

# --- Plot 1: Time series of Y with fitted linear trend ---
plot(Y, 
     main = "Log US Real GDP per Capita with Linear Trend",
     ylab = "log GDP per Capita", xlab = "Year")

# Create fitted values as a time series and overlay the trend line
Y_hat <- ts(fitted(fit_lin), start = start(Y), frequency = frequency(Y))
lines(Y_hat, col = "red", lwd = 2)

# --- Plot 2: Residuals from the linear trend regression ---
res <- ts(residuals(fit_lin), start = start(Y), frequency = frequency(Y))
plot(res, 
     main = "Residuals from Linear Trend Regression",
     ylab = "Residuals", xlab = "Year")
abline(h = 0, lty = 2)   # horizontal line at zero

#1b
#DU 是断点后的水平的变化
# --- Q1.b: Trend regression with 1 break (1973Q4) ---

# Create the time variable (1, 2, ..., T)
Time_t <- seq_along(Y)

# Identify the first break date: 1973Q4
break_year <- 1973
break_quarter <- 4
# Convert to position in the series (relative to 1947Q1)
break_index <- (break_year - 1947) * 4 + break_quarter

# Set up DU, DT dummy variables
DU1 <- ifelse(Time_t > break_index, 1, 0)                
DT1 <- ifelse(Time_t > break_index, Time_t - break_index, 0)  # trend dummy after break

# estimate trend regression: Y_t = β0 + β1*Time_t + β3*DU1 + β4*DT1 + Z_t
fit_break <- lm(as.numeric(Y) ~ Time_t + DU1 + DT1)

# Print coeffiencient estimate
summary(fit_break)

# --- Plot 1: plot time series Y with fitted trend including break ---
plot(Y, main = "Log GDP per Capita with 1973 Break Trend",
     ylab = "log GDP per Capita", xlab = "Year")

Y_hat_break <- ts(fitted(fit_break), start = start(Y), frequency = frequency(Y))
lines(Y_hat_break, col = "red", lwd = 2)

# --- Plot 2: plot Residuals from regressions---
res_break <- ts(residuals(fit_break), start = start(Y), frequency = frequency(Y))
plot(res_break, main = "Residuals from 1973 Break Regression",
     ylab = "Residuals", xlab = "Year")
abline(h = 0, lty = 2)



# --- Q1.c: Trend regression with two breaks (1973Q4 and 2008Q4) ---

# 1. Create time index (可删)
Time_t <- seq_along(Y)

# --- First break: 1973Q4 ---
break1_year <- 1973
break1_quarter <- 4
break1_index <- (break1_year - 1947) * 4 + break1_quarter

DU1 <- ifelse(Time_t > break1_index, 1, 0)
DT1 <- ifelse(Time_t > break1_index, Time_t - break1_index, 0)

# --- Second break: 2008Q4 ---
break2_year <- 2008
break2_quarter <- 4
break2_index <- (break2_year - 1947) * 4 + break2_quarter

DU2 <- ifelse(Time_t > break2_index, 1, 0)
DT2 <- ifelse(Time_t > break2_index, Time_t - break2_index, 0)

# 2. Estimate regression with two breaks
fit_2breaks <- lm(as.numeric(Y) ~ Time_t + DU1 + DT1 + DU2 + DT2)

# 3. Report results
summary(fit_2breaks)

# 4. Plot Y with fitted trend line
plot(Y, main = "Log US GDP per Capita with 1973 and 2008 Breaks",
     ylab = "log GDP per Capita", xlab = "Year")
Y_hat_2breaks <- ts(fitted(fit_2breaks), start = start(Y), frequency = frequency(Y))
lines(Y_hat_2breaks, col = "red", lwd = 2)

# 5. Plot residuals
res_2breaks <- ts(residuals(fit_2breaks), start = start(Y), frequency = frequency(Y))
plot(res_2breaks, main = "Residuals from Two-Break Regression",
     ylab = "Residuals", xlab = "Year")
abline(h = 0, lty = 2)

## Q1(d): Continuity vs Jumps at 1973 & 2008
## =========================

## Q1(d)(i): 检查 continuity 条件
# Unrestricted 回归 (允许 jump)
fit_unres <- lm(as.numeric(Y) ~ Time_t + DU1 + DT1 + DU2 + DT2)
summary(fit_unres)

# Continuity 限制：强制 β3=β5=0 （去掉 DU1, DU2）
fit_cont <- lm(as.numeric(Y) ~ Time_t + DT1 + DT2)
summary(fit_cont)

cat("条件：如果 β3=0 且 β5=0，则趋势线在 1973 和 2008 连续\n")

## Q1(d)(ii): 强制连续后的趋势模型
fit_cont <- lm(as.numeric(Y) ~ Time_t + DT1 + DT2)
summary(fit_cont)

# 斜率计算（连续模型下）
b <- coef(fit_cont)
slope_pre73  <- b["Time_t"]
slope_post73 <- b["Time_t"] + b["DT1"]
slope_post08 <- b["Time_t"] + b["DT1"] + b["DT2"]

cat(sprintf("连续模型下：\n Pre-1973 slope = %.4f\n Post-1973 slope = %.4f\n Post-2008 slope = %.4f\n",
            slope_pre73, slope_post73, slope_post08))


library(forecast)

# ---------- 0) 基础准备 ----------
Y      <- log(P)                       # 你的对数季度序列 1947Q1–2019Q4
Tn <- length(Y)
Time_t <- 1:Tn

idx_from_yq <- function(y, q, y0=1947) (y - y0)*4 + q

# 断点：1973Q4，2008Q2（你前面说明第二个断点是 2008Q2）
b1 <- idx_from_yq(1973, 4)
b2 <- idx_from_yq(2008, 2)

DU1 <- ifelse(Time_t > b1, 1, 0)
DT1 <- ifelse(Time_t > b1, Time_t - b1, 0)

DU2 <- ifelse(Time_t > b2, 1, 0)
DT2 <- ifelse(Time_t > b2, Time_t - b2, 0)

# ---------- 1) 先“去趋势”得到 Z^(j) ----------
# j = 0: Linear
fit0 <- lm(as.numeric(Y) ~ Time_t)
Z0   <- ts(residuals(fit0), start=start(Y), frequency=frequency(Y))

# j = 1: 1 Break
fit1 <- lm(as.numeric(Y) ~ Time_t + DU1 + DT1)
Z1   <- ts(residuals(fit1), start=start(Y), frequency=frequency(Y))

# j = 2: 2 Breaks
fit2 <- lm(as.numeric(Y) ~ Time_t + DU1 + DT1 + DU2 + DT2)
Z2   <- ts(residuals(fit2), start=start(Y), frequency=frequency(Y))

Z_list <- list(Z0, Z1, Z2)
spec_names <- c("Linear", "1.Break", "2.Breaks")

# ---------- 2) 对各 Z^(j) 做 AR(p)，记录 AICc 与 LB p ----------
pmax <- 10
AICc_mat <- matrix(NA_real_, nrow=pmax+1, ncol=3,
                   dimnames=list(paste0("AR",0:pmax), spec_names))
LBp_mat  <- AICc_mat

LB_lag <- min(24, floor(Tn/4))  # 季度数据建议 24

for(j in 1:3){
  Z <- Z_list[[j]]
  for(p in 0:pmax){
    eq <- Arima(Z, order=c(p,0,0), include.mean=FALSE)
    AICc_mat[p+8, j] <- eq$aicc
    
    # 用 forecast::checkresiduals 计算 Ljung–Box p 值（它会用合理的自由度）
    LBp_mat[p+8, j] <- tryCatch(
      checkresiduals(eq, plot=FALSE, lag=LB_lag)$p.value,
      error=function(e) NA_real_
    )
  }
}

cat("\nTable 4: AICc\n"); print(round(AICc_mat, 3))
cat("\nTable 5: LB p-values\n"); print(round(LBp_mat, 4))




# --- packages ---
library(urca)     # ur.df for ADF test

# --- ADF t-stat helper: type="none" 因为 Z_t 已经去除了确定性趋势/截距 ---
adf_t_none <- function(Z, p){
  # ADF(augmented DF): ΔZ_t = φ Z_{t-1} + Σ_{j=1..p} ψ_j ΔZ_{t-j} + u_t
  # ur.df 返回的 t 统计：对 φ 的 t 值
  fit <- ur.df(Z, type = "none", lags = p)
  # 在 type="none" 下，t 统计量名称为 "tau1"
  as.numeric(fit@teststat["tau1"])
}

# ---- 根据 Q2(a) 选择的滞后阶数（把你的选择填进来）----
p_lin   <- 4   # p^(0)  (Linear)
p_br1   <- 4   # p^(1)  (1 Break)
p_br2   <- 3   # p^(2)  (2 Breaks)

# ---- 计算三种设定的 ADF t 统计量 ----
adf_stats <- c(
  Linear   = adf_t_none(Z0, p_lin),
  `1 Break`= adf_t_none(Z1, p_br1),
  `2 Breaks`=adf_t_none(Z2, p_br2)
)

# 四位小数显示并做成表
adf_table <- data.frame(`ADF Statistic` = round(adf_stats, 4))
print(adf_table)

