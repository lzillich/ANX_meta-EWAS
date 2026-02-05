
################################################################################
# SETUP
################################################################################

# LOAD PATHS
source("2_Paths.R")

################################################################################
# LOAD LIBRARIES & MAKE FOLDERS TO EXPORT
################################################################################

suppressMessages({
  
  #library(DBI, lib.loc = "Z:/Bioconductorpackages/319")
  #library(tidyselect, lib.loc = "Z:/Bioconductorpackages/319")
  
  # LOAD LIBRARIES
  library(readxl)
  library(qqman)
  library(ggplot2)
  library(parallel)
  library(doParallel)
  library(writexl)
  library(car)
  library(grid)
  library(gridExtra)
  library(data.table)
  library(readr)
  library(readxl)
  library(corrplot)
  library(limma)
  library(MASS)
  library(lmtest)
  library(sandwich)
  library(crayon)
})


# MAKE FOLDERS
if (!dir.exists("output/Figures/MODEL1")) dir.create("output/Figures/MODEL1")
if (!dir.exists("output/Tables/MODEL1")) dir.create("output/Tables/MODEL1")
if (!dir.exists("output/RData/MODEL1")) dir.create("output/RData/MODEL1")


################################################################################
# IMPORT 
################################################################################

# SET WORKING DIRECTORY
setwd(dir_gen)

# LOAD SAMPLESHEET & EUROPEAN INFO
samplesheet <- as.data.frame(read_excel("output/Tables/samplesheet_after_QC.xlsx"))

# LOAD BETA VALUES
load("output/RData/beta_final_autosomes.RData")

# CTRL PROBES
load("output/RData/Positive_ctrlprobe_intensities.RData") #ctrl probes

# CELL TYPE PROPORTIONS
load("output/RData/Cell_type_proportions.RData") 

# SNPs FOR ANCESTRY PCs
load("output/RData/comb_SNPs.RData")

# GENOTYPING DATA
if (available_genotyping_data == "yes"){
  load(genotyping_path)
}

# IMPORT THEME FOR GGPLOTS
load("output/RData/theme.RData")


################################################################################
# GENERAL
################################################################################

# SELECT SAMPLES
sample_names <- intersect(samplesheet$Basename, colnames(beta))
samples <- samplesheet[which(samplesheet$Basename %in% sample_names), ]
sample_names <- samples$Basename

print(paste0("Nr of individuals included: ", length(samples$Basename))) #115
write_xlsx(samples, path = "output/Tables/Final_samplesheet_CaseCtrl.xlsx")

beta <- beta[, samples$Basename]

# VARIABLES
Age <- scale(as.numeric(samples$Age))[, 1]
smoking <- scale(as.numeric(beta["cg05575921",]))[, 1]
CaseCtrl <- factor(samples$Case_Control, levels = c("Ctrl", "Case"))
Sex <- factor(samples$Sex)
MDD <- factor(samples$MDD, levels = c("no", "yes"))

# CELL TYPE PCs
cellcounts_df <- cellcounts$prop
cellcounts_df = cellcounts_df[sample_names, ]

cell_PCs = prcomp(cellcounts_df)
cell_PCs = as.data.frame(cell_PCs$x)
colnames(cell_PCs) <- paste0("cell_", colnames(cell_PCs))
cell_PCs <- sapply(cell_PCs, scale)


# CTRL PROBE PCs
ctrl <- ctrl[, sample_names]
pca <- prcomp(na.omit(t(ctrl))) # run pca
ctrlprobe_PCAscores <- as.data.frame(pca$x) #extract PCA scores
colnames(ctrlprobe_PCAscores) <- paste0("Ctrl_", colnames(ctrlprobe_PCAscores))
ctrlprobe_PCAscores <- sapply(ctrlprobe_PCAscores, scale)

#### ANCESTRY PCs ###
# PCA
if (available_genotyping_data == "yes"){
  
  if (!sample_names %in% colnames(genotype_matrix)){
    stop("PIPELINE STOPPED. Not all sample names are available in colnames(genotype_matrix). Please either ensure overlapping sample names (Basename in samplesheet) or use available_genotyping_data == no in 2_Paths.R")
  }
  
  genotype_matrix_red <- genotype_matrix[, sample_names]
  pc <- prcomp(t(genotype_matrix_red))
}

if (available_genotyping_data == "no"){
  comb_SNPs_red <- comb_SNPs[, sample_names]
  pc <- prcomp(t(comb_SNPs_red))
}

anc_PCs <- as.data.frame(pc$x)
colnames(anc_PCs) <- paste0("anc_", colnames(anc_PCs))
anc_PCs <- sapply(anc_PCs, scale)

# MAKE DF WITH VARIABLES FOR MODEL
variables_df <- data.frame(CaseCtrl = CaseCtrl, Sex = Sex, Age = Age, smoking = smoking, MDD = MDD)
variables_df <- cbind(variables_df, cell_PCs[,1:3], ctrlprobe_PCAscores[,1:10], anc_PCs[,1:3])               

temp_variables_df <- variables_df
temp_variables_df$beta <- beta[1, ]

# TEST MULTI-COLINEARITY
vif_obj <- as.data.frame(vif(lm(paste0("beta ~", paste(colnames(variables_df), collapse="+")),
                                  data = temp_variables_df)))
write_xlsx(vif_obj, path="output/Tables/VIF_before_PC_exclusion.xlsx")

# EXCLUDE CONTROL PROBE PC CORRELATED WITH SEX
vif_obj_ctrlPCs <- data.frame(variable = rownames(vif_obj)[9:18],
                              VIF = vif_obj[9:18,1])
exclPC <- vif_obj_ctrlPCs$variable[vif_obj_ctrlPCs$VIF>5]

# REPEAT WITHOUT EXCLUDED PC
variables_df <- variables_df[,colnames(variables_df)!=exclPC]
temp_variables_df <- variables_df
temp_variables_df$beta <- beta[1, ]

# TEST MULTI-COLINEARITY
vif_obj <- as.data.frame(vif(lm(paste0("beta ~", paste(colnames(variables_df), collapse="+")),
                                data = temp_variables_df)))
colnames(vif_obj) <- "VIF"
write_xlsx(vif_obj, path="output/Tables/VIF_after_PC_exclusion.xlsx")

if (all(vif_obj$VIF<5)) { 
  cat(green("There is no evidence for multicollinearity! :)\n"))
  } else {
  cat(red("There is evidence for multicollinearity in the models and one or more predictors need to be excluded\n"))
  stop(red("Please contact Lea Zillich to discuss the next steps (lea.zillich@uniklinik-freiburg.de)\n"))
  }


### MODEL 3 ###

if (runMDD=="YES"){
# MAKE FOLDERS
if (!dir.exists("output/Figures/MODEL3")) dir.create("output/Figures/MODEL3")
if (!dir.exists("output/Tables/MODEL3")) dir.create("output/Tables/MODEL3")
if (!dir.exists("output/RData/MODEL3")) dir.create("output/RData/MODEL3")

# SELECT SAMPLES
samplesheet_m3 <- samplesheet[samplesheet$MDD=="no",]
sample_names_m3 <- intersect(samplesheet_m3$Basename, colnames(beta))
samples_m3 <- samplesheet_m3[which(samplesheet_m3$Basename %in% sample_names_m3), ]

print(paste0("Nr of individuals included: ", length(samples_m3$Basename))) #115
write_xlsx(samples_m3, path = "output/Tables/MODEL3/Final_samplesheet_model3.xlsx")

beta_m3 <- beta[, samples_m3$Basename]

# VARIABLES
Age_m3 <- scale(as.numeric(samples_m3$Age))[, 1]
smoking_m3 <- scale(as.numeric(beta_m3["cg05575921",]))[, 1]
CaseCtrl_m3 <- factor(samples_m3$Case_Control, levels = c("Ctrl", "Case"))
Sex_m3 <- factor(samples_m3$Sex)

# CELL TYPE PCs
cellcounts_df_m3 = cellcounts_df[sample_names_m3, ]

cell_PCs_m3 = prcomp(cellcounts_df_m3)
cell_PCs_m3 = as.data.frame(cell_PCs_m3$x)
colnames(cell_PCs_m3) <- paste0("cell_", colnames(cell_PCs_m3))
cell_PCs_m3 <- sapply(cell_PCs_m3, scale)


# CTRL PROBE PCs
ctrl_m3 <- ctrl[, sample_names_m3]
pca_m3 <- prcomp(na.omit(t(ctrl_m3))) # run pca
ctrlprobe_PCAscores_m3 <- as.data.frame(pca_m3$x) #extract PCA scores
colnames(ctrlprobe_PCAscores_m3) <- paste0("Ctrl_", colnames(ctrlprobe_PCAscores_m3))
ctrlprobe_PCAscores_m3 <- sapply(ctrlprobe_PCAscores_m3, scale)

#### ANCESTRY PCs ###
# PCA
if (available_genotyping_data == "yes"){
  
  if (!sample_names_m3 %in% colnames(genotype_matrix)){
    stop("PIPELINE STOPPED. Not all sample names are available in colnames(genotype_matrix). Please either ensure overlapping sample names (Basename in samplesheet) or use available_genotyping_data == no in 2_Paths.R")
  }
  
  genotype_matrix_red_m3 <- genotype_matrix[, sample_names_m3]
  pc_m3 <- prcomp(t(genotype_matrix_red_m3))
}

if (available_genotyping_data == "no"){
  comb_SNPs_red_m3 <- comb_SNPs[, sample_names_m3]
  pc_m3 <- prcomp(t(comb_SNPs_red_m3))
}

anc_PCs_m3 <- as.data.frame(pc_m3$x)
colnames(anc_PCs_m3) <- paste0("anc_", colnames(anc_PCs_m3))
anc_PCs_m3 <- sapply(anc_PCs_m3, scale)


# SELECT VARIABLES
variables_df_m3 <- data.frame(CaseCtrl = CaseCtrl_m3, Sex = Sex_m3, Age = Age_m3, smoking = smoking_m3)
variables_df_m3 <- cbind(variables_df_m3, cell_PCs_m3[,1:3], ctrlprobe_PCAscores_m3[,1:10], anc_PCs_m3[,1:3])               
variables_df_m3 <- variables_df_m3[,colnames(variables_df_m3)!=exclPC]
}


################################################################################
# RUN MODEL
################################################################################

# SELECT M VALUES
beta <- beta[row.names(beta) != "cg05575921", ] # remove cpg that is used to adjust for smoking

### MODEL 1 ###
model_formula <- as.formula(paste0("~", paste(colnames(variables_df), collapse="+")))
design <- model.matrix(model_formula, data = variables_df)
fit <- lmFit(beta, design)
fit <- eBayes(fit)

DMPs <- topTable(fit, num=Inf, coef=2, confint = TRUE)
DMPs <- DMPs[order(rownames(DMPs)), ]
DMPs$SE <- (DMPs$CI.R - DMPs$CI.L)/3.92

# EXPORT
save(DMPs, file = "output/RData/MODEL1/DMPs_model1_limma.RData")

pdf(file = "output/Figures/MODEL1/QQplot_MODEL1.pdf", width = 5, height = 5)
qq(DMPs$P.Value)
dev.off()

lambda_m1 <- qchisq(median(as.numeric(DMPs$P.Value),na.rm=T), df = 1, lower.tail = F)/qchisq(0.5, 1)
write.table(lambda_m1,file="output/RData/MODEL1/MODEL1_lambda.txt", row.names = F)

print("Analysis of model 1 completed.")

### MODEL 2 ###
# MAKE FOLDERS
if (!dir.exists("output/Figures/MODEL2")) dir.create("output/Figures/MODEL2")
if (!dir.exists("output/Tables/MODEL2")) dir.create("output/Tables/MODEL2")
if (!dir.exists("output/RData/MODEL2")) dir.create("output/RData/MODEL2")

variables_df_m2 <- variables_df[,colnames(variables_df)!="MDD"]
model_formula_m2 <- as.formula(paste0("~", paste(colnames(variables_df_m2), collapse="+")))
design_m2 <- model.matrix(model_formula_m2, data = variables_df_m2)
fit_m2 <- lmFit(beta, design_m2)
fit_m2 <- eBayes(fit_m2)

DMPs_m2 <- topTable(fit_m2, num=Inf, coef=2, confint = TRUE)
DMPs_m2 <- DMPs_m2[order(rownames(DMPs_m2)), ]
DMPs_m2$SE <- (DMPs$CI.R - DMPs$CI.L)/3.92

# EXPORT
save(DMPs_m2, file = "output/RData/MODEL2/DMPs_model2_limma.RData")

pdf(file = "output/Figures/MODEL2/QQplot_MODEL2.pdf", width = 5, height = 5)
qq(DMPs_m2$P.Value)
dev.off()

lambda_m2 <- qchisq(median(as.numeric(DMPs_m2$P.Value),na.rm=T), df = 1, lower.tail = F)/qchisq(0.5, 1)
write.table(lambda_m2,file="output/RData/MODEL2/MODEL2_lambda.txt", row.names = F)

print("Analysis of model 2 completed.")

if(runMDD=="YES"){

model_formula_m3 <- as.formula(paste0("~", paste(colnames(variables_df_m3), collapse="+")))
design_m3 <- model.matrix(model_formula_m3, data = variables_df_m3)
fit_m3 <- lmFit(beta_m3, design_m3)
fit_m3 <- eBayes(fit_m3)

DMPs_m3 <- topTable(fit_m3, num=Inf, coef=2, confint = TRUE)
DMPs_m3 <- DMPs_m3[order(rownames(DMPs_m3)), ]
DMPs_m3$SE <- (DMPs_m3$CI.R - DMPs_m3$CI.L)/3.92

# EXPORT
save(DMPs_m3, file = "output/RData/MODEL3/DMPs_model3_limma.RData")

pdf(file = "output/Figures/MODEL3/QQplot_MODEL3.pdf", width = 5, height = 5)
qq(DMPs_m3$P.Value)
dev.off()

lambda_m3 <- qchisq(median(as.numeric(DMPs_m3$P.Value),na.rm=T), df = 1, lower.tail = F)/qchisq(0.5, 1)
write.table(lambda_m3,file="output/RData/MODEL3/MODEL3_lambda.txt", row.names = F)

print("Analysis of model 3 completed.")
} else {
  print("Model 3 not run.")
}


################################################################################
# PCA
################################################################################


# CONVERT CLASSES OF SAMPLESHEET TO FACTORS
samples$AMP_Plate <- as.factor(samples$AMP_Plate)
samples$Sentrix_ID <- as.factor(samples$Sentrix_ID)
samples$Sentrix_Position <- as.factor(samples$Sentrix_Position)
samples$Sex <- as.factor(samples$Sex)
samples$Case_Control <- as.factor(samples$Case_Control)
samples$Ancestry <- as.factor(samples$Ancestry)
samples$MDD <- as.factor(samples$MDD)


#PCA & PLOTS
beta <- beta[, samples$Basename]
PCA_beta <- prcomp(t(beta)) # PCA 
pca_scores <- data.frame(PCA_beta$x[,])

# SAVE PCA SCORES
save(pca_scores, file = "output/RData/PCA_scores_beta_final_beforeExclusion.RData")

#PLOT
pc_plot <- qplot(x=PC3, y=PC4, data=pca_scores) + th + theme(legend.position = "none") 
pc_plot
ggsave("output/Figures/PCA_FINAL_beta.pdf", pc_plot, units = "cm", device = "pdf", width = 8, height = 8, dpi = 400)
save(pc_plot, file = "output/Figures/PC.RData")




outliers_pc1 <- rownames(pca_scores[which((pca_scores$PC1 > (mean(pca_scores$PC1) + 4*sd(pca_scores$PC1))) |
                                            (pca_scores$PC1 < (mean(pca_scores$PC1) - 4*sd(pca_scores$PC1)))), ])
outliers_pc2 <- rownames(pca_scores[which((pca_scores$PC2 > (mean(pca_scores$PC2) + 4*sd(pca_scores$PC2))) |
                                            (pca_scores$PC2 < (mean(pca_scores$PC2) - 4*sd(pca_scores$PC2)))), ])
outliers_pc3 <- rownames(pca_scores[which((pca_scores$PC3 > (mean(pca_scores$PC3) + 4*sd(pca_scores$PC3))) |
                                            (pca_scores$PC3 < (mean(pca_scores$PC3) - 4*sd(pca_scores$PC3)))), ])
outliers_pc4 <- rownames(pca_scores[which((pca_scores$PC4 > (mean(pca_scores$PC4) + 4*sd(pca_scores$PC4))) |
                                            (pca_scores$PC4 < (mean(pca_scores$PC4) - 4*sd(pca_scores$PC4)))), ])
outliers <- unique(c(outliers_pc1, outliers_pc2, outliers_pc3, outliers_pc4))
save(outliers, file = "output/RData/Outliers.RData")


# Diagnosis / CaseControl
pc12_Diagnosis <- qplot(x=PC1, y=PC2, data=pca_scores, colour = samples$Case_Control) + th + 
  theme(legend.position = "none")
pc23_Diagnosis <- qplot(x=PC2, y=PC3, data=pca_scores, colour = samples$Case_Control) + th + 
  theme(legend.position = "none")
pc34_Diagnosis <- qplot(x=PC3, y=PC4, data=pca_scores, colour = samples$Case_Control) + th + 
  labs(color = "CaseControl")
y_label <- textGrob("CaseControl", rot = 90, gp = gpar(fontface = "bold", fontsize = 16))
comb_Diagnosis <- grid.arrange(y_label, pc12_Diagnosis, pc23_Diagnosis, pc34_Diagnosis, nrow = 1, widths = c(1, 10, 10, 18))
comb_Diagnosis
save(pc12_Diagnosis,pc23_Diagnosis,pc34_Diagnosis,y_label,comb_Diagnosis, file = "output/Figures/PC_Diagnosis.RData")

#Sex
pc12_Sex <- qplot(x=PC1, y=PC2, data=pca_scores, colour = samples$Sex) + th + 
  theme(legend.position = "none")
pc23_Sex <- qplot(x=PC2, y=PC3, data=pca_scores, colour = samples$Sex) + th + 
  theme(legend.position = "none")
pc34_Sex <- qplot(x=PC3, y=PC4, data=pca_scores, colour = samples$Sex) + th + 
  labs(color = "Sex")
pc34_Sex
y_label <- textGrob("Sex", rot = 90, gp = gpar(fontface = "bold", fontsize = 16))
comb_Sex <- grid.arrange(y_label, pc12_Sex, pc23_Sex, pc34_Sex, nrow = 1, widths = c(1, 10, 10, 15))
save(pc12_Sex,pc23_Sex,pc34_Sex,y_label,comb_Sex, file = "output/Figures/PC_Sex.RData")

#MDD
pc12_MDD <- qplot(x=PC1, y=PC2, data=pca_scores, colour = samples$MDD) + th + 
  theme(legend.position = "none")
pc23_MDD <- qplot(x=PC2, y=PC3, data=pca_scores, colour = samples$MDD) + th + 
  theme(legend.position = "none")
pc34_MDD <- qplot(x=PC3, y=PC4, data=pca_scores, colour = samples$MDD) + th + 
  labs(color = "MDD")
pc34_MDD
y_label <- textGrob("MDD", rot = 90, gp = gpar(fontface = "bold", fontsize = 16))
comb_MDD <- grid.arrange(y_label, pc12_MDD, pc23_MDD, pc34_MDD, nrow = 1, widths = c(1, 10, 10, 15))
save(pc12_MDD,pc23_MDD,pc34_MDD,y_label,comb_MDD, file = "output/Figures/PC_MDD.RData")


#Ancestry
pc12_Anc_classif <- qplot(x=PC1, y=PC2, data=pca_scores, colour = samples$Ancestry) + th + 
  theme(legend.position = "none")
pc23_Anc_classif <- qplot(x=PC2, y=PC3, data=pca_scores, colour = samples$Ancestry) + th + 
  theme(legend.position = "none")
pc34_Anc_classif <- qplot(x=PC3, y=PC4, data=pca_scores, colour = samples$Ancestry) + th + 
  labs(color = "Ancestry")
y_label <- textGrob("Ancestry", rot = 90, gp = gpar(fontface = "bold", fontsize = 16))
comb_Anc_classif <- grid.arrange(y_label, pc12_Anc_classif, pc23_Anc_classif, pc34_Anc_classif, nrow = 1, widths = c(1, 10, 10, 20))
save(pc12_Anc_classif,pc23_Anc_classif,pc34_Anc_classif,y_label,comb_Anc_classif, file = "output/Figures/PC_Ancestry.RData")

#AMP plate
pc12_AMPplate <- qplot(x=PC1, y=PC2, data=pca_scores, colour = samples$AMP_Plate) + th + 
  theme(legend.position = "none")
pc23_AMPplate <- qplot(x=PC2, y=PC3, data=pca_scores, colour = samples$AMP_Plate) + th + 
  theme(legend.position = "none")
pc34_AMPplate <- qplot(x=PC3, y=PC4, data=pca_scores, colour = samples$AMP_Plate) + th + 
  theme(legend.position = "none")
y_label <- textGrob("AMP plate", rot = 90, gp = gpar(fontface = "bold", fontsize = 16))
comb_AMPplate <- grid.arrange(y_label, pc12_AMPplate, pc23_AMPplate, pc34_AMPplate, nrow = 1, widths = c(1, 10, 10, 10))
save(pc12_AMPplate,pc23_AMPplate,pc34_AMPplate,y_label,comb_AMPplate, file = "output/Figures/PC_AMPplate.RData")

#Sentrix position
pc12_Sentrix_Position <- qplot(x=PC1, y=PC2, data=pca_scores, colour = samples$Sentrix_Position) + th + 
  theme(legend.position = "none")
pc23_Sentrix_Position <- qplot(x=PC2, y=PC3, data=pca_scores, colour = samples$Sentrix_Position) + th + 
  theme(legend.position = "none")
pc34_Sentrix_Position <- qplot(x=PC3, y=PC4, data=pca_scores, colour = samples$Sentrix_Position) + th + 
  theme(legend.position = "none")
y_label <- textGrob("Sentrix_Position", rot = 90, gp = gpar(fontface = "bold", fontsize = 16))
comb_Sentrixpos <- grid.arrange(y_label, pc12_Sentrix_Position, pc23_Sentrix_Position, pc34_Sentrix_Position, nrow = 1, widths = c(1, 10, 10, 10))
save(pc12_Sentrix_Position,pc23_Sentrix_Position,pc34_Sentrix_Position,y_label,comb_Sentrixpos, file = "output/Figures/PC_Sentrixpos.RData")


#Sentrix ID
pc12_Sentrix_ID <- qplot(x=PC1, y=PC2, data=pca_scores, colour = samples$Sentrix_ID) + th + 
  theme(legend.position = "none")
pc23_Sentrix_ID <- qplot(x=PC2, y=PC3, data=pca_scores, colour = samples$Sentrix_ID) + th + 
  theme(legend.position = "none")
pc34_Sentrix_ID <- qplot(x=PC3, y=PC4, data=pca_scores, colour = samples$Sentrix_ID) + th +
  theme(legend.position = "none")
y_label <- textGrob("Sentrix_ID", rot = 90, gp = gpar(fontface = "bold", fontsize = 16))
comb_SentrixID <- grid.arrange(y_label, pc12_Sentrix_ID, pc23_Sentrix_ID, pc34_Sentrix_ID, nrow = 1, widths = c(1, 10, 10, 10))
save(pc12_Sentrix_ID,pc23_Sentrix_ID,pc34_Sentrix_ID,y_label,comb_SentrixID, file = "output/Figures/PC_SentrixID.RData")


#COMBINE & EXPORT
comb_individual <- grid.arrange(comb_Diagnosis, comb_Sex, comb_MDD, comb_Anc_classif, comb_AMPplate, comb_Sentrixpos, comb_SentrixID, ncol = 1)
ggsave("output/Figures/PCA_final_Groups.pdf", comb_individual, units = "cm", device = "pdf", width = 20, height = 40, dpi = 400)

  
  rm(list = ls());gc()
  
  
  