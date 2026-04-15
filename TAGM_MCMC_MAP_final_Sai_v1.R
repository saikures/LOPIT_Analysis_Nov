#BiocManager::install(c("MSnbase", "pRoloc"))

library(MSnbase)
library(pRoloc)

quant_df <-
  read.csv(
    "Novymonas_TMT_all_replicates_proper_order.csv",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

markers_df <- read.csv("Kikas_markers_2026_new.csv",
                       stringsAsFactors = FALSE)

# whitespace
#quant_df[] <- lapply(quant_df, trimws)

# column 1 = Protein IDs
id_col <- 1
#Quantitative Columns (3:46)
quant_cols <- 3:46

# duplicate ID check (make unique)
#if (anyDuplicated(quant_df[, id_col])) {
#  quant_df[, id_col] <- make.unique(quant_df[, id_col])
#}

rownames(quant_df) <- quant_df[, id_col]

# numeric data into a matrix
exprs_mat <- as.matrix(quant_df[, quant_cols])

class(exprs_mat) <- "numeric"

f_data <- data.frame(Accession = rownames(quant_df),
                     row.names = rownames(quant_df))
#empty creation
f_data$markers <- "unknown"

#mapping
idx <- match(markers_df$Accession, rownames(f_data))

valid_idx <- !is.na(idx)
valid_rows <- idx[valid_idx]

f_data$markers[valid_rows] <- markers_df$markers[valid_idx]

#MSnSet object
mydata <- MSnSet(exprs = exprs_mat, fData = f_data)

print(validObject(mydata)) #TRUE

# Normalise (Sum normalization)
mydata_norm <- normalise(mydata, method = "sum")

#PCA check (to see if data looks okay)
plot2D(mydata_norm, fcol = "markers", main = "Preview PCA")
addLegend(mydata_norm,
          fcol = "markers",
          where = "topright",
          cex = 0.6)

# Train the model
set.seed(2)
map_params <- tagmMapTrain(mydata_norm)

# Ellipse PCA plots: PC 1 and PC 2
plotEllipse(
  mydata_norm,
  map_params,
  dims = c(1, 2),
  main = "TAGM-MAP: PC1 vs PC2",
  pointArgs = list(cex = 0.8)
)

# Plot PC 1 and PC 4
plotEllipse(
  mydata_norm,
  map_params,
  dims = c(1, 4),
  main = "TAGM-MAP: PC1 vs PC4",
  pointArgs = list(cex = 0.8)
) # Adjust dot size

#Expectation Maximization Convergence: module run verify
plot(
  logPosteriors(map_params),
  type = "b",
  col = "blue",
  cex = 0.3,
  ylab = "log-posterior",
  xlab = "iteration"
)

#Prediction_localization
mydata_norm <- tagmPredict(mydata_norm, map_params)

#Visualize table:m prediction overall stats
table(fData(mydata_norm)$tagm.map.allocation)

summary(fData(mydata_norm)$tagm.map.probability)

summary(fData(mydata_norm)$tagm.map.outlier)

#Apply predictions on proteins
ptsze <- fData(mydata_norm)$tagm.map.probability
plot2D(mydata_norm, fcol = "tagm.map.allocation", cex = ptsze)
addLegend(mydata_norm,
          where = "topright",
          cex = 0.6,
          fcol = "tagm.map.allocation")

# Interactive pRolocGUI - point prediction PCAs
#library(pRolocGUI)
#pRolocVis(mydata_norm) 

library(MSnbase)
library(pRoloc)
library(coda)
library(pRolocdata)
library(BiocParallel)

marker_table <- table(fData(mydata_norm)$markers)
print(marker_table)

library(parallel)
detectCores() 

register(MulticoreParam(workers = 5, force.GC = TRUE))

mcmc_params_10 <- tagmMcmcTrain(mydata_norm, 
                               numIter = 10000, 
                               burnin = 5000,  
                               thin = 10,    
                               numChains = 10)
 
saveRDS(mcmc_params_10_kika26, file = "tagm_kika26_new.rds")

#mcmc_params_10 <- readRDS("tagm_mcmc_results_10_v3.rds")

n_chains <- length(mcmc_params_10)
n_chains

#MSnBase (mcmc) diagnostics: Convergence check
out <- mcmc_get_outliers(mcmc_params_10)
for (i in seq_len(n_chains))
  plot(out[[i]], main = paste("Chain", i), auto.layout = FALSE, col = i)

pdf("mcmc_outliers_grid.pdf", width = 12, height = 8)

par(mfrow = c(2, 2))

for (i in seq_len(length(mcmc_params_10))) {
  plot(out[[i]], 
       main = paste("Chain", i), 
       auto.layout = FALSE, 
       col = i, 
       ylab = "Outlier Probability")
}

dev.off()

summary(out[[3]]) #mean: 186

# Gelman diagnostics
gelman.diag(out, transform = FALSE)

meanAlloc <- mcmc_get_meanComponent(mcmc_params_10)
for (i in seq_len(n_chains))
  plot(meanAlloc[[i]], main = paste("Chain", i), auto.layout = FALSE, col = i)

pdf("mcmc_mean_allocation_grid.pdf", width = 12, height = 8)

par(mfrow = c(2, 2))

for (i in seq_len(n_chains)) {
  plot(meanAlloc[[i]], 
       main = paste("Chain", i, "- Mean Alloc"), 
       auto.layout = FALSE, 
       col = i,
       ylab = "Number of Allocated Proteins")
}
dev.off()

gelman.diag(out, transform = FALSE) #should be <1.2

#best performing chains
gelman.diag(out[c(3,4,6,7,10)], transform = FALSE) # Outlier: point est: 1.03; upper CI: 1.09

summary(meanAlloc[[1]])

gelman.diag(meanAlloc)
gelman.diag(meanAlloc[c(3,4,6,7,10)])   # Mean: Point est. / Upper C.I. - 1.24 / 1.56
gelman.diag(meanAlloc[c(1,2,5,8,9)])   # Mean: Point est. / Upper C.I. - 16.8 / 30.6

sapply(c(3,4,6,7,10), function(i) mean(meanAlloc[[i]]))

gelman.diag(meanAlloc[c(3,4,6,7)])   # Mean: Point est. / Upper C.I. - 1.14 / 1.37

meanoutProb <- mcmc_get_meanoutliersProb(mcmc_params_10)
gelman.diag(meanoutProb[c(3,4,6,7)]) #Mean+out: Point/UpperCI; 1.05/1.14

# Geweke diagnostics
geweke_test(out)
geweke_test(meanAlloc)
geweke_test(meanoutProb)

#Both gelman-geweke: 3,7,10; 2 from geweke and 6 from gelman

# Additional burning (if req)
mcmc_params_10_burned <- mcmc_burn_chains(mcmc_params_10, 50)
library(MSnbase)
chains(mcmc_params_10_burned)

# Re-check convergence
out2 <- mcmc_get_outliers(mcmc_params_10_burned)
geweke_test(out2)

#1,2,3,5,7,9,10 pass

#Remove problematic chains 
removeChain <- c(4, 6, 8)
mcmc_params_10_converged <- mcmc_params_10[-removeChain]

#Thin chains
mcmc_params_10_converged_thinned <- mcmc_thin_chains(mcmc_params_10_converged, freq = 5)

#Pool chains
mcmc_params_10_converged_pooled <- mcmc_pool_chains(mcmc_params_10_converged)
mcmc_params_10_converged_pooled
mcmc_params_10_converged_pooled[[1]]

mcmc_params_10_converged_pooled <- tagmMcmcProcess(mcmc_params_10_converged_pooled)
mcmc_params_10_converged_pooled

#Prediction (organelle level)
mydata_pred <- tagmPredict(object = mydata_norm,
                           params = mcmc_params_10_converged_pooled,
                           probJoint = TRUE)

write.csv(fData(mydata_pred), "tagm_mcmc_predictions_complete.csv", row.names = TRUE)

new_assign <- fData(mydata_pred)[fData(mydata_pred)$markers == "unknown", ]
write.csv(new_assign, "tagm_mcmc_newly_assigned_proteins.csv", row.names = TRUE)

high_prob <- fData(mydata_pred)[fData(mydata_pred)$tagm.mcmc.probability > 0.9, ]
write.csv(high_prob, "tagm_mcmc_high_prob.csv", row.names = TRUE)


#result: plots

par(mfrow = c(1, 2))
plot2D(mydata_pred, fcol = "tagm.mcmc.allocation",
       cex = fData(mydata_pred)$tagm.mcmc.probability,
       main = "TAGM MCMC allocations")
addLegend(mydata_pred, fcol = "markers",
          where = "topleft", ncol = 2, cex = 0.6)
plot2D(mydata_pred, fcol = "tagm.mcmc.allocation",
       cex = fData(mydata_pred)$tagm.mcmc.mean.shannon,
       main = "Visualising global uncertainty")
addLegend(mydata_pred, fcol = "markers",
          where = "topleft", ncol = 2, cex = 0.6)


cls <- getStockcol()[as.factor(fData(mydata_pred)$tagm.mcmc.allocation)]
plot(fData(mydata_pred)$tagm.mcmc.probability,
     fData(mydata_pred)$tagm.mcmc.mean.shannon,
     col = cls, pch = 19,
     xlab = "Localisation probability",
     ylab = "Shannon entropy")
addLegend(mydata_pred, fcol = "markers",
          where = "topright", ncol = 2, cex = 0.6)

library(pRolocGUI)
pRolocVis(mydata_pred)
#pRolocVis(mydata_pred, fcol = "tagm.mcmc.allocation")

#violin_plots: Check specific proteins
plot(mcmc_params_10_converged_pooled, "NESM_000009500.1")
plot(mcmc_params_10_converged_pooled, "WP_106182614.1")

#results .csvs
library(dplyr)
map_mcmc_comparison <- data.frame(
  Accession = fData(mydata_pred)$Accession,
  Original_Markers = fData(mydata_pred)$markers,
  
  # MAP predictions
  MAP_Allocation = fData(mydata_pred)$tagm.map.allocation,
  MAP_Probability = fData(mydata_pred)$tagm.map.probability,
  MAP_Outlier = fData(mydata_pred)$tagm.map.outlier,
  
  # MCMC predictions
  MCMC_Allocation = fData(mydata_pred)$tagm.mcmc.allocation,
  MCMC_Probability = fData(mydata_pred)$tagm.mcmc.probability,
  MCMC_Prob_Lower = fData(mydata_pred)$tagm.mcmc.probability.lowerquantile,
  MCMC_Prob_Upper = fData(mydata_pred)$tagm.mcmc.probability.upperquantile,
  MCMC_Shannon = fData(mydata_pred)$tagm.mcmc.mean.shannon,
  MCMC_Outlier = fData(mydata_pred)$tagm.mcmc.outlier,
  MCMC_Joint = fData(mydata_pred)$tagm.mcmc.joint
)

write.csv(map_mcmc_comparison, "TAGM_MAP_vs_MCMC_Comparison.csv", row.names = FALSE)

library(ggplot2)
ggplot(map_mcmc_comparison, aes(x = MAP_Allocation, y = MCMC_Allocation)) +
  geom_count() +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "TAGM-MAP vs TAGM-MCMC Predictions",
       x = "MAP Allocation",
       y = "MCMC Allocation")

ggsave("TAGM_MAP_vs_MCMC_comparison.png", width = 12, height = 10)
