# Code for FSRM588 Final Project
# By: Eva Demsky, Gireeshee Pendela, Sanjana Umesh Sawant, Veera Jeeshitha Kolla

# Clear everything
rm(list = ls())

# Install libraries
library(dplyr)
library(tidyr)
library(ggplot2)
library(ISLR2)
library(MASS)
library(glmnet)

# Please change the file path to where you would like the graphs to be saved:
folder <- "C:/Users/ed744/Documents/Master's Classes/Financial Data Mining/Project/Presentation/Graphs"
setwd(folder)

### Define a function to make a separate graph for selected parameters #########################################################

pca_ridge_lasso <- function(n = 500, p = 100, tau_1, lambda, nruns){
  
  # Looping to simulate multiple datasets and get multiple betas
  # List to save vectors of norms
  all_pca_norms <- list()
  ridge_norms <- c()
  lasso_norms <- c()
  
  for (i in 1:nruns){
    # Each vector of norms
    pca_norms <- c()
    
    ### Simulate a dataset
    
    # Set seed
    set.seed(i)
    
    # Simulate a multivariate normal matrix X (n x p)
    mean_vector <- rep(0, p)
    cov_matrix <- diag(1, p)
    # Edit the matrix to have the first entry be tau_1
    cov_matrix[1,1] <- tau_1
    X <- mvrnorm(n, mu = mean_vector, Sigma = cov_matrix)
    
    # Define the first principal direction and the error term
    v_1 <- rep(0, p)
    # Make the first entry 1
    v_1[1] <- 1
    # Convert to a matrix
    v_1 <- matrix(v_1, ncol = 1)
    # Coefficient on X
    beta <- lambda * v_1
    # Error term
    error <- matrix(rnorm(n, mean = 0, sd = 1), ncol = 1)  # N(0,1)
    # Formula for y
    y <- X%*%beta + error
    
    # Turn into dataframe
    data <- as.data.frame(X)
    # Change column names
    names(data) <- gsub("V", "x", names(data))
    
    # Run PCA on this simulated data to extract beta #
    
    # Loop over different numbers of components
    for (m in 1:p){
      
      # Run PCA
      pr.out <- prcomp(data, scale. = TRUE)
      
      # Extract the principal components to use in regression
      components <- as.data.frame(pr.out$x[,1:m])
      
      # Add y to the dataframe
      components$y <- as.vector(y)
      
      # Run least squares using principal components (without an intercept)
      fit <- lm(y ~ -1 + ., data = components)
      
      # Extract the coefficients (gamma)
      gamma_hat <- matrix(fit$coefficients, ncol = 1)
      
      # Multiply gamma_hat by the rotation to get beta_hat
      beta_hat <- pr.out$rotation[,1:m] %*% gamma_hat
      
      # Calculate the norm of the difference between beta_hat and the true beta
      pca_norm <- t(beta_hat - beta)%*%cov_matrix%*%(beta_hat - beta)
      
      # Add the norm to the list
      pca_norms <- append(pca_norms, pca_norm)
    }
    
    # Append norms to all_pca_norms list
    all_pca_norms[[i]] <- pca_norms
    
    # Run this for Ridge #
    
    # Store variables of interest in x and y
    # Remove intercept here because glmnet will generate it
    x_var <- model.matrix(y ~ ., data)[,-1]
    y_var <- y
    
    # Run cross validation to find the best tuning parameter for Ridge regression
    # Use alpha = 1 for Lasso and alpha = 0 for Ridge
    set.seed(i)
    cv.ridge <- cv.glmnet(x_var, y_var, alpha = 0, standardize = TRUE)
    bestlam <- cv.ridge$lambda.min
    
    # Run ridge using the best lambda
    ridge.mod <- glmnet(x_var, y_var, alpha = 0, lambda = bestlam)
    
    # Extract coefficients
    beta_ridge <- coef(ridge.mod)[-1]
    
    # Calculate the norm
    ridge_norm <- t(beta_ridge - beta)%*%cov_matrix%*%(beta_ridge - beta)
    
    # Append norms to ridge_norms list
    ridge_norms <- ridge_norm
    
    # Run this for Lasso #
    
    # Run cross validation to find the best tuning parameter for Lasso regression
    # Use alpha = 1 for Lasso and alpha = 0 for Ridge
    set.seed(i)
    cv.lasso <- cv.glmnet(x_var, y_var, alpha = 1, standardize = TRUE)
    bestlam <- cv.lasso$lambda.min
    
    # Run ridge using the best lambda
    lasso.mod <- glmnet(x_var, y_var, alpha = 1, lambda = bestlam)
    
    # Extract coefficients
    beta_lasso <- coef(lasso.mod)[-1]
    
    # Calculate the norm
    lasso_norm <- t(beta_lasso - beta)%*%cov_matrix%*%(beta_lasso - beta)
    
    # Append norms to ridge_norms list
    lasso_norms <- lasso_norm
  }
  
  # Take the average of all_pca_norms to get one vector of norms to plot
  avg_pca_norms <- colMeans(do.call(rbind, all_pca_norms))
  avg_ridge_norm <- mean(ridge_norms)
  avg_lasso_norm <- mean(lasso_norms)
  
  
  # Graph using ggplot #
  
  num_components <- 1:p
  
  # Need to re-format the data to wide format to have group
  graph_data <- data.frame(num_components = num_components, PCA = avg_pca_norms, 
                           Ridge = avg_ridge_norm, Lasso = avg_lasso_norm)%>%
    pivot_longer(cols = c("PCA", "Ridge", "Lasso"), names_to = "Method", values_to = "Norm")%>%
    mutate(Method = factor(Method, levels = c("PCA","Ridge","Lasso")))
  
  # Plot the data- want different y-axis limits if p = 500
  if (p==500){
    ggplot(graph_data, aes(x = num_components, y = Norm, color = Method, linetype = Method)) +
      geom_line(linewidth = 1) +
      scale_linetype_manual(values = c("solid", "dashed", "dotted"))+
      scale_color_manual(values = c("#00BA38", "blue", "red"))+
      labs(x = "Number of Principal Components",
           y = "Estimation Error") +
      coord_cartesian(ylim=c(0, 10))+
      theme_minimal()+
      theme(legend.position = "bottom",
            legend.title = element_blank(),
            panel.grid.major.x = element_blank(),
            panel.grid.minor.x = element_blank(),
            legend.key.size = unit(2, "lines"))
  } else {
    ggplot(graph_data, aes(x = num_components, y = Norm, color = Method, linetype = Method)) +
      geom_line(linewidth = 1) +
      scale_linetype_manual(values = c("solid", "dashed", "dotted"))+
      scale_color_manual(values = c("#00BA38", "blue", "red"))+
      labs(x = "Number of Principal Components",
           y = "Estimation Error") +
      theme_minimal()+
      theme(legend.position = "bottom",
            legend.title = element_blank(),
            panel.grid.major.x = element_blank(),
            panel.grid.minor.x = element_blank(),
            legend.key.size = unit(2, "lines"))
  }
  
  
  # Save graph
  ggsave(paste0("Norm_by_Components_tau_", as.character(tau_1),"_lambda_", as.character(lambda), "_p_", as.character(p), ".jpg"), plot=last_plot(),
          width = 15, height = 10, units = "cm")
  
  # Extract the number of components with lowest norm
  print(which.min(avg_pca_norms))
}
  
# Initial results: run the function fixing all parameters
pca_ridge_lasso(tau_1 = 1.5, lambda = 0.5, nruns = 499)

# Varying p: run the function for different values of p keeping everything else constant
pca_ridge_lasso(tau_1 = 1.5, lambda = 0.5, nruns = 499, p = 250)
pca_ridge_lasso(tau_1 = 1.5, lambda = 0.5, nruns = 499, p = 500)

### Varying lambda ###############################################################################

# Set number of observations and number of predictors
n <- 500
p <- 100
# Set tau_1
tau_1 <- 1.5
nruns <- 199

# Run as a for loop for lambda keeping all other values constant
pca_min_norms <- c()
min_components <- c()
pca_boxplot <- data.frame(Norm = numeric(), Lambda = numeric())
ridge_min_norms <- c()
lasso_min_norms <- c()
lambdas <- seq(.1,1,.1)

for (lambda in lambdas){
  # Looping to simulate multiple datasets and get multiple betas
  # List to save vectors of norms
  all_pca_norms <- list()
  ridge_norms <- c()
  lasso_norms <- c()
  
  for (i in 1:nruns){
    # Each vector of norms
    pca_norms <- c()
    
    ### Simulate a dataset
    
    # Set seed
    set.seed(i)
    
    # Simulate a multivariate normal matrix X (n x p)
    mean_vector <- rep(0, p)
    cov_matrix <- diag(1, p)
    # Edit the matrix to have the first entry be tau_1
    cov_matrix[1,1] <- tau_1
    X <- mvrnorm(n, mu = mean_vector, Sigma = cov_matrix)
    
    # Define the first principal direction and the error term
    v_1 <- rep(0, p)
    # Make the first entry 1
    v_1[1] <- 1
    # Convert to a matrix
    v_1 <- matrix(v_1, ncol = 1)
    # Coefficient on X
    beta <- lambda * v_1
    # Error term
    error <- matrix(rnorm(n, mean = 0, sd = 1), ncol = 1)  # N(0,1)
    # Formula for y
    y <- X%*%beta + error
    
    # Turn into dataframe
    data <- as.data.frame(X)
    # Change column names
    names(data) <- gsub("V", "x", names(data))
    
    # Run PCA on this simulated data to extract beta #
    
    # Loop over different numbers of components
    for (m in 1:p){
      
      # Run PCA
      pr.out <- prcomp(data, scale. = TRUE)
      
      # Extract the principal components to use in regression
      components <- as.data.frame(pr.out$x[,1:m])
      
      # Add y to the dataframe
      components$y <- as.vector(y)
      
      # Run least squares using principal components (without an intercept)
      fit <- lm(y ~ -1 + ., data = components)
      
      # Extract the coefficients (gamma)
      gamma_hat <- matrix(fit$coefficients, ncol = 1)
      
      # Multiply gamma_hat by the rotation to get beta_hat
      beta_hat <- pr.out$rotation[,1:m] %*% gamma_hat
      
      # Calculate the norm of the difference between beta_hat and the true beta
      pca_norm <- (t(beta_hat - beta)%*%cov_matrix%*%(beta_hat - beta))/lambda^2
      
      # Add the norm to the list
      pca_norms <- append(pca_norms, pca_norm)
    }
    
    # Append norms to all_pca_norms list
    all_pca_norms[[i]] <- pca_norms
    
    # Run this for Ridge #
    
    # Store variables of interest in x and y
    # Remove intercept here because glmnet will generate it
    x_var <- model.matrix(y ~ ., data)[,-1]
    y_var <- y
    
    # Run cross validation to find the best tuning parameter for Ridge regression
    # Use alpha = 1 for Lasso and alpha = 0 for Ridge
    set.seed(i)
    cv.ridge <- cv.glmnet(x_var, y_var, alpha = 0, standardize = TRUE)
    bestlam <- cv.ridge$lambda.min
    
    # Run ridge using the best lambda
    ridge.mod <- glmnet(x_var, y_var, alpha = 0, lambda = bestlam)
    
    # Extract coefficients
    beta_ridge <- coef(ridge.mod)[-1]
    
    # Calculate the norm
    ridge_norm <- (t(beta_ridge - beta)%*%cov_matrix%*%(beta_ridge - beta))/lambda^2
    
    # Append norms to ridge_norms list
    ridge_norms <- ridge_norm
    
    # Run this for Lasso #
    
    # Run cross validation to find the best tuning parameter for Lasso regression
    # Use alpha = 1 for Lasso and alpha = 0 for Ridge
    set.seed(i)
    cv.lasso <- cv.glmnet(x_var, y_var, alpha = 1, standardize = TRUE)
    bestlam <- cv.lasso$lambda.min
    
    # Run ridge using the best lambda
    lasso.mod <- glmnet(x_var, y_var, alpha = 1, lambda = bestlam)
    
    # Extract coefficients
    beta_lasso <- coef(lasso.mod)[-1]
    
    # Calculate the norm
    lasso_norm <- (t(beta_lasso - beta)%*%cov_matrix%*%(beta_lasso - beta))/lambda^2
    
    # Append norms to ridge_norms list
    lasso_norms <- lasso_norm
  }
  
  # Take the average of all_pca_norms to get one vector of norms to plot
  pca_all_runs <- as.data.frame(do.call(rbind, all_pca_norms))
  avg_pca_norms <- colMeans(do.call(rbind, all_pca_norms))
  avg_ridge_norm <- mean(ridge_norms)
  avg_lasso_norm <- mean(lasso_norms)
  
  # Append the minimum norm for each method to their respective vectors
  pca_min <- min(avg_pca_norms)
  min_components <- append(min_components, which.min(avg_pca_norms))
  pca_min_norms <- append(pca_min_norms, pca_min)
  one_boxplot <- data.frame(Norm = pca_all_runs[,which.min(avg_pca_norms)], Lambda = rep(lambda,nruns))
  pca_boxplot <- rbind(pca_boxplot, one_boxplot)
  ridge_min_norms <- append(ridge_min_norms, avg_ridge_norm)
  lasso_min_norms <- append(lasso_min_norms, avg_lasso_norm)
  
  # Print that loop is done
  print(paste0("Lambda = ", lambda, " is done."))
}


# Graph using ggplot #

# Need to re-format the data to wide format to have group
graph_data <- data.frame(Lambda = lambdas, min_components = min_components, PCA = pca_min_norms,
                         Ridge = ridge_min_norms, Lasso = lasso_min_norms)%>%
  pivot_longer(cols = c("PCA", "Ridge", "Lasso"), names_to = "Method", values_to = "Norm")%>%
  mutate(Method = factor(Method, levels = c("PCA","Ridge","Lasso")))

# Turn lambda into a factor variable for the boxplot
pca_boxplot <- pca_boxplot %>%
  mutate(Lambda = as.factor(Lambda))
graph_sub_data <- filter(graph_data, Method != "PCA")%>%
  mutate(Lambda = as.factor(Lambda))

# Plot
ggplot() +
  geom_boxplot(data = pca_boxplot, aes(x = Lambda, y = Norm, fill = "PCA"), alpha = 0.6, , outlier.colour = "#00BA38") +
  stat_boxplot(data = pca_boxplot, aes(x = Lambda, y = Norm), geom = "errorbar", width = 0.25) +
  geom_line(data = graph_sub_data, aes(x = Lambda, y = Norm, color = Method, group = Method, linetype = Method), size = 1.2) +
  scale_fill_manual(name = NULL, values = c("PCA" = "#00BA38")) +
  scale_color_manual(name = NULL, values = c("Ridge" = "blue", "Lasso" = "red")) +
  scale_linetype_manual(name = NULL, values = c("dashed", "dotted")) +
  theme_minimal() +
  guides(fill = guide_legend(override.aes = list(shape = NA)))+
  theme(legend.position = "bottom",
        legend.key.size = unit(2, "lines"),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank())+
  labs(x = expression(lambda),
       y = "Minimum Estimation Error")


# Save graph
ggsave(paste0("Norm_Changing_Lambda.jpg"), plot=last_plot(),
       width = 15, height = 10, units = "cm")

# Graph of components vs lambda values
ggplot(graph_data, aes(x = Lambda, y = min_components)) +
  geom_line(linewidth = 1, color = "blue") +
  geom_point(color="blue")+
  labs(x = expression(lambda),
       y = "Optimal Number of Principal Components") +
  theme_minimal()+
  theme(legend.position = "bottom",
        legend.title = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank())

# Save graph
ggsave(paste0("Components_Changing_Lambda.jpg"), plot=last_plot(),
       width = 15, height = 10, units = "cm")


### Varying tau_1 ###############################################################################

# Set number of observations and number of predictors
n <- 500
p <- 100
# Set lambda
lambda <- .5
nruns <- 199

# Run as a for loop for lambda keeping all other values constant
pca_min_norms <- c()
pca_boxplot <- data.frame(Norm = numeric(), Tau = numeric())
ridge_min_norms <- c()
lasso_min_norms <- c()
min_components <- c()
taus <- c(1.5, 5, 10, 100, 500, 1000, 2000, 3000, 4000)

for (tau_1 in taus){
  # Looping to simulate multiple datasets and get multiple betas
  # List to save vectors of norms
  all_pca_norms <- list()
  ridge_norms <- c()
  lasso_norms <- c()
  
  for (i in 1:nruns){
    # Each vector of norms
    pca_norms <- c()
    
    ### Simulate a dataset
    
    # Set seed
    set.seed(i)
    
    # Simulate a multivariate normal matrix X (n x p)
    mean_vector <- rep(0, p)
    cov_matrix <- diag(1, p)
    # Edit the matrix to have the first entry be tau_1
    cov_matrix[1,1] <- tau_1
    X <- mvrnorm(n, mu = mean_vector, Sigma = cov_matrix)
    
    # Define the first principal direction and the error term
    v_1 <- rep(0, p)
    # Make the first entry 1
    v_1[1] <- 1
    # Convert to a matrix
    v_1 <- matrix(v_1, ncol = 1)
    # Coefficient on X
    beta <- lambda * v_1
    # Error term
    error <- matrix(rnorm(n, mean = 0, sd = 1), ncol = 1)  # N(0,1)
    # Formula for y
    y <- X%*%beta + error
    
    # Turn into dataframe
    data <- as.data.frame(X)
    # Change column names
    names(data) <- gsub("V", "x", names(data))
    
    # Run PCA on this simulated data to extract beta #
    
    # Loop over different numbers of components
    for (m in 1:p){
      
      # Run PCA
      pr.out <- prcomp(data, scale. = TRUE)
      
      # Extract the principal components to use in regression
      components <- as.data.frame(pr.out$x[,1:m])
      
      # Add y to the dataframe
      components$y <- as.vector(y)
      
      # Run least squares using principal components (without an intercept)
      fit <- lm(y ~ -1 + ., data = components)
      
      # Extract the coefficients (gamma)
      gamma_hat <- matrix(fit$coefficients, ncol = 1)
      
      # Multiply gamma_hat by the rotation to get beta_hat
      beta_hat <- pr.out$rotation[,1:m] %*% gamma_hat
      
      # Calculate the norm of the difference between beta_hat and the true beta
      pca_norm <- t(beta_hat - beta)%*%cov_matrix%*%(beta_hat - beta)
      
      # Add the norm to the list
      pca_norms <- append(pca_norms, pca_norm)
    }
    
    # Append norms to all_pca_norms list
    all_pca_norms[[i]] <- pca_norms
    
    # Run this for Ridge #
    
    # Store variables of interest in x and y
    # Remove intercept here because glmnet will generate it
    x_var <- model.matrix(y ~ ., data)[,-1]
    y_var <- y
    
    # Run cross validation to find the best tuning parameter for Ridge regression
    # Use alpha = 1 for Lasso and alpha = 0 for Ridge
    set.seed(i)
    cv.ridge <- cv.glmnet(x_var, y_var, alpha = 0, standardize = TRUE)
    bestlam <- cv.ridge$lambda.min
    
    # Run ridge using the best lambda
    ridge.mod <- glmnet(x_var, y_var, alpha = 0, lambda = bestlam)
    
    # Extract coefficients
    beta_ridge <- coef(ridge.mod)[-1]
    
    # Calculate the norm
    ridge_norm <- t(beta_ridge - beta)%*%cov_matrix%*%(beta_ridge - beta)
    
    # Append norms to ridge_norms list
    ridge_norms <- ridge_norm
    
    # Run this for Lasso #
    
    # Run cross validation to find the best tuning parameter for Lasso regression
    # Use alpha = 1 for Lasso and alpha = 0 for Ridge
    set.seed(i)
    cv.lasso <- cv.glmnet(x_var, y_var, alpha = 1, standardize = TRUE)
    bestlam <- cv.lasso$lambda.min
    
    # Run ridge using the best lambda
    lasso.mod <- glmnet(x_var, y_var, alpha = 1, lambda = bestlam)
    
    # Extract coefficients
    beta_lasso <- coef(lasso.mod)[-1]
    
    # Calculate the norm
    lasso_norm <- t(beta_lasso - beta)%*%cov_matrix%*%(beta_lasso - beta)
    
    # Append norms to ridge_norms list
    lasso_norms <- lasso_norm
  }
  
  # Take the average of all_pca_norms to get one vector of norms to plot
  pca_all_runs <- as.data.frame(do.call(rbind, all_pca_norms))
  avg_pca_norms <- colMeans(do.call(rbind, all_pca_norms))
  avg_ridge_norm <- mean(ridge_norms)
  avg_lasso_norm <- mean(lasso_norms)
  
  # Append the minimum norm for each method to their respective vectors
  pca_min <- min(avg_pca_norms)
  min_components <- append(min_components, which.min(avg_pca_norms))
  one_boxplot <- data.frame(Norm = pca_all_runs[,which.min(avg_pca_norms)], Tau = rep(tau_1,nruns))
  pca_boxplot <- rbind(pca_boxplot, one_boxplot)
  pca_min_norms <- append(pca_min_norms, pca_min)
  ridge_min_norms <- append(ridge_min_norms, avg_ridge_norm)
  lasso_min_norms <- append(lasso_min_norms, avg_lasso_norm)
  
  # Print that loop is done
  print(paste0("Tau = ", tau_1, " is done."))
}


# Graph using ggplot #

# Graph of norms vs tau_1 values
# Need to re-format the data to wide format to have group
graph_data <- data.frame(Tau = taus, min_components = min_components, PCA = pca_min_norms,
                         Ridge = ridge_min_norms, Lasso = lasso_min_norms)%>%
  pivot_longer(cols = c("PCA", "Ridge", "Lasso"), names_to = "Method", values_to = "Norm")%>%
  mutate(Method = factor(Method, levels = c("PCA", "Ridge", "Lasso")))


# Turn tau into a factor variable for the boxplot
pca_boxplot <- pca_boxplot %>%
  mutate(Tau = as.factor(Tau))
graph_sub_data <- filter(graph_data, Method != "PCA")%>%
  mutate(Tau = as.factor(Tau))

# Plot
ggplot() +
  geom_boxplot(data = pca_boxplot, aes(x = Tau, y = Norm, fill = "PCA"), alpha = 0.6, , outlier.colour = "#00BA38") +
  stat_boxplot(data = pca_boxplot, aes(x = Tau, y = Norm), geom = "errorbar", width = 0.25) +
  geom_line(data = graph_sub_data, aes(x = Tau, y = Norm, color = Method, group = Method, linetype = Method), size = 1.2) +
  scale_fill_manual(name = NULL, values = c("PCA" = "#00BA38")) +
  scale_color_manual(name = NULL, values = c("Ridge" = "blue", "Lasso" = "red")) +
  scale_linetype_manual(name = NULL, values = c("dashed", "dotted")) +
  theme_minimal() +
  coord_cartesian(ylim=c(0, 200))+
  guides(fill = guide_legend(override.aes = list(shape = NA)))+
  theme(legend.position = "bottom",
        legend.key.size = unit(2, "lines"),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank())+
  labs(x = expression(tau[1]),
       y = "Minimum Estimation Error")

# Save graph
ggsave(paste0("Norm_Changing_Tau.jpg"), plot=last_plot(),
       width = 15, height = 10, units = "cm")

# Graph of components vs tau_1 values
ggplot(graph_data, aes(x = Tau, y = min_components)) +
  geom_line(linewidth = 1, color = "blue") +
  geom_point(color="blue")+
  labs(x = expression(tau[1]),
       y = "Optimal Number of Principal Components") +
  theme_minimal()+
  theme(legend.position = "bottom",
        legend.title = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank())

# Save graph
ggsave(paste0("Components_Changing_Tau.jpg"), plot=last_plot(),
       width = 15, height = 10, units = "cm")
