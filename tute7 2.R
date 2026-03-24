library(forecast)
library(urca)

#parameters
n <- 100        # Sample size
phi1 <- 0.9     # True value of phi1
p <- 2          # Lag length of AR model
t <- (p+1):n    

reps <- 1000    # Number of repetitions

#initialise container matrix
# For storing model selection outcomes by ADF and AIC
ur <- matrix(nrow=reps, ncol=2)
colnames(ur) <- c("ADF", "AIC")

# Matrix of forecast errors for each replication
ForecastErrors <- matrix(nrow=reps, ncol=4)
colnames(ForecastErrors) <- c("ARIMA110", "ARIMA200", "ADF", "AIC")

# For storing model selection outcomes by ADF and AIC
ur <- matrix(nrow=reps, ncol=2)
colnames(ur) <- c("ADF", "AIC")

# Matrix of forecast errors for each replication
ForecastErrors <- matrix(nrow=reps, ncol=4)
colnames(ForecastErrors) <- c("ARIMA110", "ARIMA200", "ADF", "AIC")

print(ur)        # This should be a matrix of 0's and 1's

print(ForecastErrors)      # This should be a matrix of forecast errors

#code structure
set.seed(42)
for (r in 1:reps){
  
  # a. Generate Y
  if (phi1==1){
    Y <- arima.sim(n=n+1, model=list(order=c(0,1,0)))[-1]
  } else {
    Y <- arima.sim(n=n+1, model=list(ar=phi1))
  }
  
  # Keep aside Y[n+1] (last element) for forecast evaluation
  Yf <- Y[n+1]
  # Use Y1,...,Yn (first n elements) as the estimation sample
  Y <- Y[1:n]
  Y <- arima.sim(n=n+1, model = list(order = c(0,1,0)))
  print(Y)
  
  # b. Estimate ARIMA(2,0,0) and ARIMA(1,1,0) models for Y
  
  # Estimation of AR(2) model
  ARIMA200 <- lm(Y[t]~Y[t-1]+Y[t-2])
  
  # Estimation of ARIMA(1,1,0) model
  DY <- Y[t]-Y[t-1]
  DY1 <- Y[t-1]-Y[t-2]
  ARIMA110 <- lm(DY[t]~DY[t-1])
  
  # c. Compute and store 1-step-ahead forecast errors for each model
  #    in columns 1 and 2 of ForecastErrors
  
  b1 <- ARIMA110$coefficients
  ForecastErrors[r,1] <- Yf - (Y[n]+b1[1]+b1[2]*DY[length(DY)])
  
  b2 <- ARIMA200$coefficients
  ForecastErrors[r,2] <- Yf - (b2[1]+b2[2]*Y[n]+b2[3]*Y[n-1])
  
  # d. ADF test on Y, store decision in column 1 of ur
  
  # ADF test with drift, lags=1 (include one augmenting term)
  adf_tstat = ur.df(Y, type="drift", lags=1)@teststat[1]
  ur[r,1] <- 1*(punitroot(adf_tstat, N=n, trend="c", statistic="t")>0.05)
  
  # Store forecast error of ADF-chosen model in col 3 of ForecastErrors
  
  # If ADF test selects unit root use ARIMA110 forecast error:
  if (ur[r,1]==1){
    ForecastErrors[r,3] <- ForecastErrors[r,1]  
  } else { 
    # otherwise use ARIMA200 forecast error:
    ForecastErrors[r,3] <- ForecastErrors[r,2]  
  }
  # e. AIC choice between ARIMA(2,0,0) and ARIMA(1,1,0)
  
  # Store decision in column 2 of ur
  ur[r,2] <- 1*(AIC(ARIMA110)<AIC(ARIMA200))
  
  # Store forecast error of AIC-chosen model in col 4 of ForecastErrors
  if (ur[r,2]==1){
    # If AIC selects unit root use ARIMA110 forecast error:
    ForecastErrors[r,4] <- ForecastErrors[r,1]  
  } else {
    # otherwise use ARIMA200 forecast error:
    ForecastErrors[r,4] <- ForecastErrors[r,2]  
  }
}
head(ur)
head(ForecastErrors)

# Selection proportions:
UnitRootSelected <- apply(ur,2,mean)*100
print(UnitRootSelected)

RMSE <- sqrt(apply(ForecastErrors^2,2,mean))
print(round(RMSE, 5))
n <- 100        # Sample size
p <- 2          # Lag length of AR model
t <- (p+1):n
reps <- 1000    # Number of repetitions

# True value of phi1
phi1_values <- c(1, 0.95, 0.9, 0.85, 0.8, 0.7, 0.6, 0.5)

# Stores model selection results for each phi1 (should be 8x2)
my_ur = matrix(nrow=length(phi1_values), ncol=2)
colnames(my_ur) <- c("ADF", "AIC")
rownames(my_ur) <- paste0("phi1=", phi1_values)

# Stores RMSE results for each phi1 (should be 8x4)
my_RMSE = matrix(nrow=length(phi1_values), ncol=4)
colnames(my_RMSE) <- c("ARIMA110", "ARIMA200", "ADF", "AIC")
rownames(my_RMSE) <- paste0("phi1=", phi1_values)
for (i in 1:length(phi1_values)){
  
  phi1 = phi1_values[i]
  
  ur <- matrix(nrow=reps, ncol=2)
  colnames(ur) <- c("ADF", "AIC")
  
  ForecastErrors <- matrix(nrow=reps, ncol=4)
  colnames(ForecastErrors) <- c("ARIMA110", "ARIMA200", "ADF", "AIC")
  
  set.seed(42)
  for (r in 1:reps){
    # a. Generate Y
    if (phi1==1){
      Y <- arima.sim(n=n+1, model=list(order=c(0,1,0)))[-1]
    } else {
      Y <- arima.sim(n=n+1, model=list(ar=phi1))
    }
    
    # Keep aside Y[n+1] (last element) for forecast evaluation
    Yf <- Y[n+1]
    # Use Y1,...,Yn (first n elements) as the estimation sample
    Y <- Y[1:n]
    Y <- arima.sim(n=n+1, model = list(order = c(0,1,0)))
    print(Y)
    
    # b. Estimate ARIMA(2,0,0) and ARIMA(1,1,0) models for Y
    
    # Estimation of AR(2) model
    ARIMA200 <- lm(Y[t]~Y[t-1]+Y[t-2])
    
    # Estimation of ARIMA(1,1,0) model
    DY <- Y[t]-Y[t-1]
    DY1 <- Y[t-1]-Y[t-2]
    ARIMA110 <- lm(DY[t]~DY[t-1])
    
    # c. Compute and store 1-step-ahead forecast errors for each model
    #    in columns 1 and 2 of ForecastErrors
    
    b1 <- ARIMA110$coefficients
    ForecastErrors[r,1] <- Yf - (Y[n]+b1[1]+b1[2]*DY[length(DY)])
    
    b2 <- ARIMA200$coefficients
    ForecastErrors[r,2] <- Yf - (b2[1]+b2[2]*Y[n]+b2[3]*Y[n-1])
    
    # d. ADF test on Y, store decision in column 1 of ur
    
    # ADF test with drift, lags=1 (include one augmenting term)
    adf_tstat = ur.df(Y, type="drift", lags=1)@teststat[1]
    ur[r,1] <- 1*(punitroot(adf_tstat, N=n, trend="c", statistic="t")>0.05)
    
    # Store forecast error of ADF-chosen model in col 3 of ForecastErrors
    
    # If ADF test selects unit root use ARIMA110 forecast error:
    if (ur[r,1]==1){
      ForecastErrors[r,3] <- ForecastErrors[r,1]  
    } else { 
      # otherwise use ARIMA200 forecast error:
      ForecastErrors[r,3] <- ForecastErrors[r,2]  
    }
    # e. AIC choice between ARIMA(2,0,0) and ARIMA(1,1,0)
    
    # Store decision in column 2 of ur
    ur[r,2] <- 1*(AIC(ARIMA110)<AIC(ARIMA200))
    
    # Store forecast error of AIC-chosen model in col 4 of ForecastErrors
    if (ur[r,2]==1){
      # If AIC selects unit root use ARIMA110 forecast error:
      ForecastErrors[r,4] <- ForecastErrors[r,1]  
    } else {
      # otherwise use ARIMA200 forecast error:
      ForecastErrors[r,4] <- ForecastErrors[r,2]  
    }
  }
  
  my_ur[i,] <- apply(ur, 2, mean)*100
  my_RMSE[i,] <- sqrt(apply(ForecastErrors^2, 2, mean))
  
}

print(my_ur)
print(round(my_RMSE,4))
print(t(my_ur))
print(round(my_RMSE,4))

