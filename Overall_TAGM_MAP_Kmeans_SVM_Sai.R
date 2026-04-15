#BiocManager::install(c("MSnbase", "pRoloc"))

library(MSnbase)
library(pRoloc)

quant_df <-
  read.csv(
    "Novymonas_TMT_all_replicates_proper_order.csv",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

markers_df <- read.csv("Edited_Markers_modified.csv",
                       stringsAsFactors = FALSE)

# column 1 = Protein IDs
id_col <- 1
#Quantitative Columns (3:46)
quant_cols <- 3:46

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

library(ggplot2)
library(scales)
library(pRoloc)

pred_table <- table(fData(mydata_norm)$tagm.map.allocation)
df_pred <- as.data.frame(pred_table)
colnames(df_pred) <- c("Organelle", "Predicted_Count")

marker_table <- table(fData(mydata_norm)$markers)
df_marker <- as.data.frame(marker_table)
colnames(df_marker) <- c("Organelle", "Marker_Count")

plot_data <- merge(df_pred, df_marker, by = "Organelle", all.x = TRUE)
plot_data[is.na(plot_data)] <- 0
plot_data <- plot_data[plot_data$Organelle != "unknown", ]

plot_data$Ratio <- plot_data$Marker_Count / plot_data$Predicted_Count

classes <- sort(unique(plot_data$Organelle))
my_cols <- getStockcol()[1:length(classes)]
names(my_cols) <- classes

ggplot(plot_data, aes(y = Organelle, fill = Organelle)) +
  
  geom_col(aes(x = 1), 
           alpha = 0.3, 
           width = 0.7) +
  
  geom_col(aes(x = Ratio), 
           alpha = 1.0, 
           width = 0.7) +
  
  geom_text(aes(x = 1, label = paste0("(", Predicted_Count, ")")), 
            hjust = 1.2,
            size = 3.5,
            fontface = "plain",
            color = "black") +
  
  scale_fill_manual(values = my_cols) +
  scale_y_discrete(limits = rev) + 
  scale_x_continuous(labels = scales::percent,
                     expand = expansion(mult = c(0, 0.05))) +
  
  labs(title = "TAGM MAP predicted proteins: Edited_markers_modified", 
       x = "Proportion of Cluster", 
       y = "") +
  theme_minimal() +
  theme(legend.position = "none",
        axis.text.y = element_text(size = 10, face = "plain"),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.x = element_blank())


#-------
#-------

# K-means clustering (Unsupervised)

mydata_norm_kmeans_only <- mydata_norm
fData(mydata_norm_kmeans_only)$markers <- NULL

mydata_norm_kmeans24 = MLearn( ~ ., filterNA(mydata_norm_kmeans_only), kmeansI, centers=24)

kmeans_clusters = as.data.frame(unlist(mydata_norm_kmeans24@RObject$cluster))
colnames(kmeans_clusters) = "Cluster"

write.csv(kmeans_clusters, "Novymonas_Sai_kmeans24.csv", quote = F, row.names = T) 

mydata_norm_kmeans24 = addMarkers(mydata_norm, markers = "Novymonas_Sai_kmeans24.csv", 
                                  mcol = "Cluster", fcol = "Accession", verbose = T)

library("randomcoloR")
set.seed(68)
kmeanscolors = distinctColorPalette(21)
set.seed(69)
plot2D(mydata_norm_kmeans24, fcol = "Cluster", method = "t-SNE", col = kmeanscolors)
addLegend(mydata_norm_kmeans24, fcol = "Cluster", where = "topleft", bty = "n", cex = .5)

# Hierarchical clustering of markers
mrkHClust(mydata_norm, fcol = "markers")
# Quality separation metrics
qs = QSep(mydata_norm)
plot(qs)
levelPlot(qs)


#-------
#-------

# SVM (supervised)

# Create class weights
w = table(getMarkers(mydata_norm, verbose = TRUE))
w <- 1/w[names(w) != "unknown"] #reciprocal weighting (accuracy)
svmMarked  = svmOptimisation(filterNA(mydata_norm), fcol = "markers", 
                             times = 100, xval = 5, classWeights = w, verbose = FALSE)                        
svmresMarked = svmClassification(filterNA(mydata_norm), fcol = "markers", assessRes = svmMarked)  
processingData(svmresMarked)  
preds1 = getPredictions(svmresMarked, fcol = "svm", mcol = "markers")   
medSVM = median(fData(svmresMarked)$svm.scores)  #median svm score: .524
preds2 = getPredictions(svmresMarked, fcol = "svm", t = medSVM, mcol = "markers") 
ts1 = tapply(fData(preds1)$'svm.scores', fData(preds1)$'svm', median)
preds3 = getPredictions(svmresMarked, fcol = "svm", t = ts1, mcol = "markers") 

save.image("Novymonas_Original_Marker_predictions3.Rdata")
#load("Novymonas_Original_Marker_predictions3.Rdata")
# write.csv(fData(preds2), "Novymonas_Original_Marker_predictions3.csv", row.names = F, quote = F)
# # Plugged the gene list into Biomart for properties. Manually assembled into PCP_properties.csv
# write.csv(data.frame(ts1), file = "Novymonas_Original_Marker_classifications3.csv", quote = F, row.names = F)

write.csv(fData(preds3), "Novymonas_Original_Marker_predictions3.csv", row.names = F, quote = F)
write.csv(data.frame(ts1), file = "Novymonas_Original_Marker_classifications3.csv", quote = F, row.names = F)

#
# tSNE
set.seed(69)
plot2D(preds1, fcol = "svm", method = "t-SNE")
addLegend(preds1, fcol = "svm", where = "bottomleft", bty = "n", cex = .5)
set.seed(69)
plot2D(preds2, fcol = "svm.pred", method = "t-SNE")
addLegend(preds2, fcol = "svm.pred", where = "topleft", bty = "n", cex = .5)
set.seed(69)
plot2D(preds3, fcol = "svm.pred", method = "t-SNE")
addLegend(preds3, fcol = "svm.pred", where = "topright", bty = "n", cex = .5)

# Summary Table
library(gt)
library(dplyr)
tmp1 = merge(data.frame(table(fData(preds3)$'markers')), data.frame(table(fData(preds3)$'svm')), by = "Var1")
preds3_compare = merge(tmp1, data.frame(table(fData(preds3)$'svm.pred')))
colnames(preds3_compare) = c("Organellar Compartment", "# Markers", "# Predicted", "# Predicted (post-filtering)")
preds3_compare$Description = c("acidocalcisomes", "Cell membrane Cluster 1", "Cell membrane Cluster 2", 
                               "cytoplasm", "Cytosolic ribosomes", "ER", "ES", "ES_cluster_1", 
                               "ES_cluster_close", "Glycosome_cluster_ES", "glycosomes", "Golgi", 
                               "gp63", "Intraflagellar transport", "lysosomes", "mitochondrial matrix", 
                               "Mitochondrial ribosomes", "Mitochondrial RNA-editing", 
                               "Mitochondrion_cluster_ES", "nucleus", "proteasome alpha subunit enriched", 
                               "proteasome beta subunit enriched", "proteasome regulatory particle")
preds3_compare = preds3_compare %>% 
  bind_rows(summarise_all(., ~if(is.numeric(.)) sum(.) else "Total"))
preds3_compare$Description[18] = "."
preds3_compare$SVMmed = c(as.numeric(ts1), 0)
write.csv(preds3_compare, "SVMpredictions_Summary_pred3.csv", row.names = F, quote = F)

preds3_compare %>% gt() %>% cols_align(align = "center") 


# kmeans vs SVM
library(ggplot2)
kmeans_data <- fData(mydata_norm_kmeans24)

kmeanssvm = fData(preds3)
kmeanssvm$Cluster <- kmeans_data$Cluster[match(kmeanssvm$Accession, kmeans_data$Accession)]
kmeanssvm$Cluster = factor(kmeanssvm$Cluster, levels=c("1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12", "13", "14", "15", "16", "17", "18", "19", "20", "21", "22", "23", "24"))

ggplot(kmeanssvm) + geom_count(aes(x=Cluster, y=svm.pred, color = ..n.., size = ..n..)) + 
  guides(color="legend") +
  xlab("K-means Cluster") + ylab("SVM Predicted Compartment")


# Klebsiella? (original code artifact #)
#table(fData(preds2[grep(pattern = "WP_*", x = fData(preds2)$'Accession')])$'svm.pred')
#plotDist(preds2[grep(pattern = "WP_*", x = fData(preds2)$'Accession')], fcol = "svm.pred")

set.seed(69)
tsnes = plot2D(preds3, fcol ="svm.pred", method = "t-SNE")
#preds3 = preds3[rownames(tsnes), ]

library(pRolocGUI)
pRolocVis(preds3, methargs = list(preds3), method = "none")



#------- (plotting SVMpredictions)
# library(tidyr)
# library(ggplot2)
# library(dplyr)
# 
# plot_data = preds3_compare %>%
#   filter(`Organellar Compartment` != "Total") %>%
#   select(`Organellar Compartment`, `# Markers`, `# Predicted`, `# Predicted (post-filtering)`) %>%
#   pivot_longer(cols = c(`# Predicted`, `# Predicted (post-filtering)`),
#                names_to = "Type",
#                values_to = "Count")
# 

#----All methods comparisons

comparison_df <- data.frame(Accession = fData(mydata_norm)$Accession, Original_Markers = fData(mydata_norm)$markers, 
  TAGM_Prediction = fData(mydata_norm)$tagm.map.allocation, TAGM_Probability = fData(mydata_norm)$tagm.map.probability,
  Kmeans_Cluster = fData(mydata_norm_kmeans24)$Cluster,
  SVM_Prediction = fData(preds3)$svm.pred, SVM_Score = fData(preds3)$svm.scores)

comparison_df <- comparison_df %>%
  mutate(Consensus_Label = ifelse(as.character(TAGM_Prediction) == as.character(SVM_Prediction), 
                                  as.character(TAGM_Prediction), 
                                  "No Consensus"), as.character(Kmeans_Cluster))

write.csv(comparison_df, "TAGM_MAP_KMC_SVM_Comparison.csv", row.names = FALSE)

head(comparison_df)

# TAGM_MAP vs SVM 
library(ggplot2)
ggplot(comparison_df, aes(x = TAGM_Prediction, y = SVM_Prediction)) +
  geom_count() +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "TAGM-MAP vs SVM Predictions")

ggsave("TAGM_vs_SVM_comparison.png", width = 12, height = 10)

#per organelle
agreement_summary <- comparison_df %>%
  filter(Original_Markers != "unknown") %>%
  group_by(Original_Markers) %>%
  summarise(
    n = n(), TAGM_correct = sum(TAGM_Prediction == Original_Markers), SVM_correct = sum(SVM_Prediction == Original_Markers),
    Both_correct = sum(TAGM_Prediction == Original_Markers & 
                         SVM_Prediction == Original_Markers),
    TAGM_accuracy = TAGM_correct / n * 100,
    SVM_accuracy = SVM_correct / n * 100,
    Consensus_accuracy = Both_correct / n * 100
  )

write.csv(agreement_summary, "Method_Accuracy_by_Organelle_TAGM_MAP_SVM.csv", row.names = FALSE)


