BiocManager::install("microbiome")
install.packages("lmerTest")
BiocManager::install("qvalue")
install.packages("reactable")
install.packages("caret")
BiocManager::install("mixOmics")
install.packages("devtools")
devtools::install_github("jonathanth/mixOmicsCaret")
install.packages("pROC")
install.packages("MetBrewer")
library(phyloseq)
library(microbiome)
library(lmerTest)
library(qvalue)
library(reactable)
library(caret)
library(mixOmics)
library(mixOmicsCaret)
library(pROC)
library(MetBrewer)
library(tidyverse)

my_phyloseq <- readRDS("~/Desktop/M.S./first/Metagenomics/phyloseq_examples_host_depletion.rds")
seed <- 2026
set.seed(seed)
my_phyloseq_da <- my_phyloseq %>% 
  subset_taxa(., Domain %in% "k__Bacteria") %>%
  prune_taxa(taxa_sums(.) > 0, .) %>%
  microbiome::transform(., 'clr') 

view(sample_data(my_phyloseq))

sample_data(my_phyloseq_da) <- sample_data(my_phyloseq) %>% 
  data.frame() %>%
  mutate(treatment = case_when(
    control == 1 ~ "0",
    depletion_method1 == 1 ~ "1",
    depletion_method2 == 1 ~ "2",
    depletion_method3 == 1 ~ "3",
    depletion_method4 == 1 ~ "4",
    depletion_method5 == 1 ~ "5",
    .default = NA_character_)) %>%
  sample_data

lmer_function <- function(phyloseq_lmer) {
  
  lmer_taxa_rel_clr <- data.frame()
  
  all <- phyloseq_lmer %>% taxa_sums() %>% length()
  
  for(i in 1:all) {
    
    otu_table <- phyloseq_lmer %>% otu_table %>% t
    
    taxa_data <- otu_table[,i] %>% data.frame()
    
    lme_data <- merge(taxa_data, sample_data(phyloseq_lmer), by = 0) %>% column_to_rownames("Row.names")
    
    lme4_formula <- paste(names(taxa_data), "~ treatment + (1|subject_id)") 
    
    class_result <- tryCatch({
      model <- lmerTest::lmer(formula = lme4_formula, data = lme_data)
      summary(model) %>%
        .$coefficients %>%
        data.frame(check.names = FALSE) %>%
        mutate(feature = colnames(otu_table)[i]) %>%
        rownames_to_column("value") %>%
        subset(value %in% c("treatment1", "treatment2","treatment3","treatment4", "treatment5"))
    } %>% suppressMessages(), 
    error = function(e) {
      message(paste("Error in model for taxon", i, ":", e$message))
      return(NULL)
    }) 
    
    lmer_taxa_rel_clr <- rbind(lmer_taxa_rel_clr,
                               class_result) %>%
      remove_rownames()
    
    
  } 
  lmer_taxa_rel_clr
}


da_result <- lmer_function(my_phyloseq_da)
da_result <- da_result %>%
  mutate(qval = qvalue::qvalue(`Pr(>|t|)`, lambda = 0)$qvalue,
         p_bh = p.adjust(p = `Pr(>|t|)`, method = "BH")) %>%
  suppressMessages()

da_result %>% reactable::reactable(searchable = T, sortable = T, filterable = T)

species_italic <- function(data) { 
  clean <- gsub("_A|_B", "", data)
  clean <- gsub("_", " ", clean)
  clean <- gsub("[.]", " ", clean)
  clean <- gsub("\\[|\\]", "", clean)
  clean <- trimws(gsub("\\s+", " ", clean))
  
  out <- ifelse(
    grepl("(?i)host\\s*unknown", clean),              
    paste0("'", clean, "'"),
    NA_character_
  )
  
  is_phage_code <- grepl("(?i)^vsgb\\d+", clean)      
  
  out[is.na(out) & is_phage_code] <- vapply(clean[is.na(out) & is_phage_code], function(x) {
    toks  <- strsplit(x, "\\s+")[[1]]
    gidxs <- which(grepl("^[A-Z][a-z]+$", toks))      
    if (length(gidxs)) {
      genus  <- toks[tail(gidxs, 1)]
      prefix <- sub(paste0("\\s*", genus, "$"), "", x)
      paste0("'", prefix, "'~italic('", genus, "')")
    } else {
      paste0("'", x, "'")                            
    }
  }, character(1))
  
  remain <- is.na(out)
  out[remain] <- ifelse(
    grepl(" sp", clean[remain]), {
      parts  <- strsplit(clean[remain], " sp", fixed = TRUE)
      genus  <- vapply(parts, `[`, character(1), 1)
      strain <- vapply(parts, function(p) ifelse(length(p) > 1, trimws(p[2]), ""), character(1))
      paste0("italic('", genus, "')~'sp.'~'", strain, "'")
    },
    paste0("italic('", clean[remain], "')")
  )
  
  return(out)
}

da_result <- bind_rows(da_result, .id = "Taxa") %>%
 
  left_join(., 
            my_phyloseq_da %>%
              tax_table() %>%
              as("matrix") %>%
              as.data.frame(stringsAsFactors = FALSE) %>%
              rownames_to_column("feature")) %>%
  mutate(alpha  = if_else(qval <= 0.1, 0.9, 0.05),
         
         feature = species_italic(feature),
         label_candidate = case_when(
           qval <= 0.1 ~ feature,
           TRUE ~ NA_character_),
         
         label_left  = if_else(Estimate < 0, label_candidate, NA_character_),
         label_right = if_else(Estimate > 0, label_candidate, NA_character_)) 

da_result %>%
  ggplot(. ,
         aes(x = Estimate, y = -log10(qval), color = value)) +
  geom_hline(yintercept = 1, color = "gray70") +  
  geom_vline(xintercept = 0, color = "gray70") +
  geom_point(, size = 2, stroke = 0)

da_result %>%
  ggplot(. ,
         aes(x = Estimate, y = -log10(qval), color = value)) +
  geom_hline(yintercept = 1, color = "gray70") +   # q=0.1
  geom_vline(xintercept = 0, color = "gray70") +
  geom_point(, size = 2, stroke = 0) +
  facet_wrap(~ value, ncol = 3) 

df_ml_st1 <- my_phyloseq_da %>% 
  {
    data <- my_phyloseq_da
    otu_table <- otu_table(data) %>% 
      t() %>%
      data.frame()
    sample_data <- sample_data(data) %>% 
      data.frame()
    otu_table %>%
      mutate(`sample_type_1` = as.factor(sample_data$sample_type == "sample_type_1"))
  }

set.seed(seed)
train_index_st1 <- createDataPartition(df_ml_st1$sample_type_1, p = 0.8, list = FALSE)
df_ml_train_st1 <- df_ml_st1[train_index_st1, ]
df_ml_test_st1 <- df_ml_st1[-train_index_st1, ]

ctrl_n5 <- caret::trainControl(
  method = "repeatedcv",
  number = 5, 
  repeats = 10,
  returnResamp = "all",
  savePredictions = "all",
  classProbs = TRUE,           
  allowParallel = TRUE,
  verboseIter = FALSE            
)


spls_model_clr_st1_t1 <- caret::train(as.numeric(`sample_type_1`) ~ ., 
                                      data=df_ml_train_st1,
                                      method=mixOmicsCaret::get_mixOmics_spls(),
                                      preProc=c("center", "scale"),
                                      tuneGrid=expand.grid(ncomp=3,
                                                           keepX=seq(10, df_ml_train_st1 %>% length %>% (\(x) floor(x / 10) * 10)(), 10),
                                                           keepY=1),
                                      trControl=ctrl_n5)

eval_list_spls_st1_t1 <- spls_evaluation(list(spls_model_clr_st1_t1)) %>% suppressMessages()

list(spls_model_clr_st1_t1)[[1]]$pred %>%
  separate(Resample, c("Fold", "Rep")) %>%
  group_by(ncomp, keepX, Rep) %>%
  summarize(auc = pROC::auc(predictor = pred, obs, direction = "<") %>% suppressMessages() %>% as.numeric, .groups = "drop") %>%
  ggplot(aes(x = factor(keepX), y = auc)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(aes(color = factor(ncomp)), alpha = 0.2, show.legend = FALSE) +
  geom_hline(yintercept = 0.5) +
  #ylim(c(0.6,0.9)) +
  facet_grid(. ~ ncomp) +
  scale_color_brewer(palette = "Set1", name = NULL) +
  theme_bw() + theme(strip.background = element_blank()) +
  xlab("Number of variables") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  ggtitle("Prediction result of sample type 1, facetted by ncomp")

spls_model_clr_st1_t2 <- caret::train(as.numeric(`sample_type_1`) ~ ., 
                                      data=df_ml_train_st1,
                                      method=mixOmicsCaret::get_mixOmics_spls(),
                                      preProc=c("center", "scale"),
                                      tuneGrid=expand.grid(ncomp=2,
                                                           keepX=1:30,
                                                           keepY=1),
                                      trControl=ctrl_n5)

list(spls_model_clr_st1_t2)[[1]]$pred %>%
  separate(Resample, c("Fold", "Rep")) %>%
  group_by(ncomp, keepX, Rep) %>%
  summarize(auc = pROC::auc(predictor = pred, obs, direction = "<") %>% suppressMessages() %>% as.numeric, .groups = "drop") %>%
  ggplot(aes(x = factor(keepX), y = auc)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(aes(color = factor(ncomp)), alpha = 0.2, show.legend = FALSE) +
  geom_hline(yintercept = 0.5) +
  #ylim(c(0.6,0.9)) +
  facet_grid(. ~ ncomp) +
  scale_color_brewer(palette = "Set1", name = NULL) +
  theme_bw() + theme(strip.background = element_blank()) +
  xlab("Number of variables") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  ggtitle("Prediction result of sample type 1, after parameter tuning")

spls_model_clr_st1_t3 <- caret::train(as.numeric(`sample_type_1`) ~ ., 
                                      data=df_ml_train_st1,
                                      method=mixOmicsCaret::get_mixOmics_spls(),
                                      preProc=c("center", "scale"),
                                      tuneGrid=expand.grid(ncomp=2,
                                                           keepX=6,
                                                           keepY=1),
                                      trControl=ctrl_n5)

dat_train <- df_ml_train_st1 
y <- as.numeric(dat_train$sample_type_1 == T)
fm <- spls_model_clr_st1_t3$finalModel
scores <- fm$variates$X              
loadX  <- fm$loadings$X 

sign_flip <- rep(1, ncol(scores))

for (c in seq_len(ncol(scores))) {
  if (cor(scores[, c], y, use = "complete.obs") < 0) {
    sign_flip[c] <- -1
  }
}
scores <- sweep(scores, 2, sign_flip, `*`)
loadX  <- sweep(loadX,  2, sign_flip, `*`)

load_tab <- map_dfr(seq_len(ncol(loadX)), function(c){
  tibble(
    var     = rownames(loadX),
    loading = as.numeric(loadX[, c]),
    comp    = c
  )
})

load_tab <- load_tab

feat <- unique(load_tab$var)
X <- dat_train[, feat, drop = FALSE]
ok <- complete.cases(y, X)
delta <- colMeans(X[ok & y==1, , drop=FALSE]) - colMeans(X[ok & y==0, , drop=FALSE])
annot <- tibble(var = names(delta), delta = as.numeric(delta),
                `Sample type 1` = factor(ifelse(delta>0, "+ Sample type 1","- Sample type 1"),
                                         levels=c("+ Sample type 1","- Sample type 1")))

plot_df <- load_tab %>%
  left_join(annot, by="var")

topK <- spls_model_clr_st1_t3$bestTune$keepX
plot_df_top <- plot_df %>%
  group_by(comp) %>%
  slice_max(order_by = abs(loading), n = topK, with_ties = FALSE) %>%
  ungroup()

spls_laoding_data <- rbind(
  left_join(
    plot_df_top %>%
      mutate(tax=gsub("^X[.]", "", var), Species=paste0("s__", var)),
    my_phyloseq_da %>% 
      tax_table() %>% data.frame, by="Species") %>%  
    arrange(desc(abs(loading))) %>% 
    dplyr::select(-var) %>%
    mutate(data  = "Sample type 1"))

spls_laoding_data$Phylum <- gsub("_", "-", spls_laoding_data$Phylum)

col_list <- spls_laoding_data %>% 
  .$`Sample type 1` %>% 
  unique %>%
  .[order(.)]

col_list <- col_list %>%{
  data <- .
  colors_class <- MetBrewer::met.brewer("Austria", n =length(data)) %>% c()
  names(colors_class) <- data
  colors_class
}

spls_laoding_data %>%
  head(spls_model_clr_st1_t3$bestTune$keepX * 2) %>% 
  mutate(data  = "Sample type 1",
         comp = dplyr::case_when(
           comp == "1" ~ "Component 1",
           comp == "2" ~ "Component 2",
           TRUE ~ NA_character_
         )) 

sPLS_loadings_plot <- spls_laoding_data %>%
  head(spls_model_clr_st1_t3$bestTune$keepX * 2) %>% 
  mutate(data  = "Sample type 1",
         comp = dplyr::case_when(
           comp == "1" ~ "Component 1",
           comp == "2" ~ "Component 2",
           TRUE ~ NA_character_
         )) %>%
  ggplot(aes(fct_reorder(tax, loading),
             loading, fill=`Sample type 1`)) +
  geom_bar(stat="identity", color="black", lwd=.2) + 
  coord_flip() + 
  ylab("sPLS loadings") +
  facet_wrap(~comp, ncol = 1, scale = "free_y") +
  xlab("Sample type 1 signature at species level") +
  scale_fill_manual(values = col_list)  +
  scale_x_discrete(labels = function(x) as.expression(parse(text = species_italic(x)))) +  
  theme_classic() +
  theme(legend.position = "top",
        text=element_text(size=10, color = "black"),
        axis.text.y=element_text(color = "black"),
        axis.text.x=element_text(color = "black"))

sPLS_loadings_plot

tibble::tibble(
  model_name = c("T1", "T1", "T2", "T2", "T3", "T3"),
  dataset = c("Train", "Test", "Train", "Test", "Train", "Test"),
  auc = c(
    pROC::roc(df_ml_train_st1$sample_type_1, 
              predict(spls_model_clr_st1_t1, newdata = df_ml_train_st1), 
              quiet = TRUE)$auc,
    pROC::roc(df_ml_test_st1$sample_type_1,
              predict(spls_model_clr_st1_t1, newdata = df_ml_test_st1),
              quiet = TRUE)$auc,
    
    pROC::roc(df_ml_train_st1$sample_type_1,
              predict(spls_model_clr_st1_t2, newdata = df_ml_train_st1),
              quiet = TRUE)$auc,
    pROC::roc(df_ml_test_st1$sample_type_1,
              predict(spls_model_clr_st1_t2, newdata = df_ml_test_st1),
              quiet = TRUE)$auc,
    
    pROC::roc(df_ml_train_st1$sample_type_1, 
              predict(spls_model_clr_st1_t3, newdata = df_ml_train_st1),
              quiet = TRUE)$auc,
    pROC::roc(df_ml_test_st1$sample_type_1,
              predict(spls_model_clr_st1_t3, newdata = df_ml_test_st1),
              quiet = TRUE)$auc
  ))

roc_train_st1 <- pROC::roc(df_ml_train_st1$sample_type_1,
                           predict(spls_model_clr_st1_t1, newdata = df_ml_train_st1),
                           direction = "<",quiet = TRUE)

roc_test_st1 <- pROC::roc(df_ml_test_st1$sample_type_1,
                          predict(spls_model_clr_st1_t1, newdata = df_ml_test_st1),
                          direction = "<", quiet = TRUE)

pROC::ggroc(
  list(Train = roc_train_st1, Test = roc_test_st1),
  legacy.axes = TRUE, linewidth = 1) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray") +
  theme_bw() +
  coord_equal() +
  labs(title = "ROC curves of sample type 1", 
       x = "1 - Specificity", 
       y = "Sensitivity")