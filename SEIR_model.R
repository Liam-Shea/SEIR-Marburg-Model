# Load the deSolve package, which provides functions for solving differential equations
library(deSolve)

# -------------------------------
# SEIR MODEL FUNCTION
# -------------------------------
# Define the SEIR model as a function
# time: current time step
# state: vector of current values for S, E, I, R compartments
# parameters: vector containing beta, sigma, gamma, and N
seir_model <- function(time, state, parameters) {
  with(as.list(c(state, parameters)), {
    
    # Apply intervention: reduce transmission rate (beta) by 50% after day 60
    beta_t <- ifelse(time > 60, beta * 0.5, beta)
    
    # SEIR model differential equations
    dS <- -beta_t * S * I / N        # Susceptible: decrease due to infection
    dE <- beta_t * S * I / N - sigma * E  # Exposed: increase from S, decrease as they become infectious
    dI <- sigma * E - gamma * I      # Infectious: increase from E, decrease as they recover
    dR <- gamma * I                   # Recovered: increase as infectious individuals recover
    
    # Return the rates of change
    return(list(c(dS, dE, dI, dR)))
  })
}

# -------------------------------
# PARAMETERS
# -------------------------------
# Define the model parameters
parameters <- c(
  beta = 0.16,   # Transmission rate
  sigma = 1/7,   # Rate of progression from exposed to infectious (1/incubation period)
  gamma = 1/10,  # Recovery rate (1/infectious period)
  N = 10000      # Total population
)

# -------------------------------
# INITIAL CONDITIONS
# -------------------------------
# Initial number of individuals in each compartment
state <- c(
  S = 9990,  # Susceptible
  E = 5,     # Exposed
  I = 5,     # Infectious
  R = 0      # Recovered
)

# -------------------------------
# TIME (smaller step for accuracy)
# -------------------------------
# Define the time steps for the simulation (0 to 200 days, step of 0.1 day)
time <- seq(0, 200, by = 0.1)

# -------------------------------
# RUN MODEL
# -------------------------------
# Solve the SEIR differential equations
output <- ode(y = state,
              times = time,
              func = seir_model,
              parms = parameters)

# Convert output to a data frame for easier plotting and analysis
output <- as.data.frame(output)

# -------------------------------
# PLOT 1: INFECTIOUS CURVE
# -------------------------------
# Plot the number of infectious individuals over time
plot(output$time, output$I, type = "l", lwd = 2,
     xlab = "Time (days)",
     ylab = "Infectious individuals",
     main = "SEIR Model - Marburg Virus Forecast")

# -------------------------------
# PLOT 2: ALL COMPARTMENTS
# -------------------------------
# Plot all compartments (S, E, I, R) over time
matplot(output$time, output[,2:5], type = "l", lwd = 2,
        xlab = "Time (days)",
        ylab = "Population",
        main = "SEIR Model Dynamics",
        col = 1:4, lty = 1)

# Add a legend to differentiate the compartments
legend("right",
       legend = c("Susceptible", "Exposed", "Infectious", "Recovered"),
       col = 1:4, lty = 1, lwd = 2)

# -------------------------------
# KEY OUTPUTS
# -------------------------------
# Calculate key model outcomes
peak_I <- max(output$I)                 # Maximum number of infectious individuals
peak_day <- output$time[which.max(output$I)]  # Day on which peak occurs
final_size <- tail(output$R, 1)        # Total number of individuals recovered at the end (final size)

# Print the results
print(paste("Peak infections:", round(peak_I)))
print(paste("Peak day:", round(peak_day)))
print(paste("Total affected (final size):", round(final_size)))
