# ==============================================================================
# GGPICRUST2 DEEP ANALYSIS PIPELINE: GROUPS-TARGETED
# ==============================================================================
# Optimized for: meta.csv (Y IDs) and functional tables (Y IDs)
# ==============================================================================

message("--- Initializing Environment ---")
options(repos = c(CRAN = "https://cran.microsoft.com/snapshot/2023-04-20"))

# Robust Package Loading
pkg_load <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message(paste("Installing", pkg, "..."))
    install.packages(pkg, dependencies = TRUE, type = "binary")
  }
}

suppressPackageStartupMessages({
  pkg_load("tidyverse"); library(tidyverse)
  pkg_load("ggpubr"); library(ggpubr)
  pkg_load("ggrepel"); library(ggrepel)
  pkg_load("vegan"); library(vegan)
  pkg_load("patchwork"); library(patchwork)
  pkg_load("RColorBrewer"); library(RColorBrewer)
  pkg_load("ggExtra"); library(ggExtra)
  pkg_load("ComplexHeatmap"); library(ComplexHeatmap)
  pkg_load("MicrobiomeStat"); library(MicrobiomeStat)
  pkg_load("ggpicrust2"); library(ggpicrust2)
})

# High-Contrast "Nature" Palette
distinct_cols <- c(
  "#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#ebeb10ff", 
  "#A65628", "#F781BF", "#000000", "#8DD3C7", "#BEBADA", "#FB8072", 
  "#80B1D3", "#FDB462", "#B3DE69", "#FCCDE5"
)

get_groups_palette <- function(n) {
  if(n <= length(distinct_cols)) return(distinct_cols[1:n])
  return(colorRampPalette(distinct_cols)(n))
}

# Robust Label Cleaning: No Abbreviations, No IDs
clean_lab_pro <- function(s) {
  if(is.na(s) || s == "") return("")
  if(grepl(";", s)) s <- sub("^[^;]+;\\s*", "", s)
  s <- sub("^[^:\\s]+:\\s*", "", s)
  s <- gsub("^[A-Z][0-9a-z]{4,6}[: ]*", "", s)
  s <- gsub("\\[.*?\\]", "", s)
  s <- trimws(s)
  substr(s, 1, 1) <- toupper(substr(s, 1, 1))
  return(s)
}

# ------------------------------------------------------------------------------
# SECTION 2: PROCESS ALL FOLDERS
# ------------------------------------------------------------------------------
base_dir <- "c:/Users/Ram/Desktop"
target_folders <- c("maaslin3")

for (folder in target_folders) {
  work_dir <- file.path(base_dir, folder)
  if(!dir.exists(work_dir)) {
    message(paste("Skipping missing directory:", work_dir))
    next
  }
  
  setwd(work_dir)
  output_dir <- "GGPICRUST2_PRO_RESULTS"
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  
  message(sprintf("\n======================================================="))
  message(sprintf(" PROCESSING FOLDER: %s", folder))
  message(sprintf("=======================================================\n"))
  
  if(!file.exists("meta2.csv")) {
    message("   Skipping: meta.csv not found.")
    next
  }
  
  # 1. LOAD METADATA
  meta <- read.csv("meta2.csv", check.names=FALSE)
  colnames(meta)[1] <- "sample_name"
  meta$Groups <- factor(meta$Groups)
  
  datasets <- list(
    list(name="KO", path="ko_descript.tsv"),
    list(name="Pathways", path="pathways_descript.tsv")
  )
  
  # PCA internally defined to use output_dir from current env
  run_groups_pca <- function(abund, meta, prefix) {
    message("   ... PCA Ordination")
    data_norm <- log1p(abund)
    pca_res <- prcomp(t(data_norm), scale. = TRUE)
    var_exp <- round(pca_res$sdev^2 / sum(pca_res$sdev^2) * 100, 1)
    
    n_groups <- length(unique(meta$Groups))
    my_pal <- get_groups_palette(n_groups)
    
    df <- data.frame(
      PC1 = pca_res$x[,1], 
      PC2 = pca_res$x[,2], 
      Groups = factor(meta$Groups)
    )
    
    group_counts <- table(df$Groups)
    valid_groups <- names(group_counts)[group_counts >= 4]
    
    p <- ggplot(df, aes(x=PC1, y=PC2, color=Groups, fill=Groups)) +
      geom_point(size=6, alpha=0.9, stroke=1.2) +
      labs(title=paste(prefix, "- Functional Ordination (PCA)"), 
           subtitle=paste("PICRUSt2 Predicted Profiles | N =", nrow(df), "Samples"),
           x=paste0("PC1 (", var_exp[1], "%)"), 
           y=paste0("PC2 (", var_exp[2], "%)")) +
      theme_pubr(base_size = 18) + 
      scale_color_manual(values=my_pal) + 
      scale_fill_manual(values=my_pal) +
      theme(
        plot.title = element_text(hjust = 0.5, size=28, face="bold", margin=margin(t=20, b=10)),
        plot.subtitle = element_text(hjust = 0.5, size=20, face="italic", margin=margin(b=20)),
        legend.position = "right",
        legend.title = element_text(face="bold", size=16),
        legend.text = element_text(size=14)
      )
    
    if (length(valid_groups) > 0) {
      p <- p + stat_ellipse(data=subset(df, Groups %in% valid_groups), geom="polygon", alpha=0.15, color=NA, level=0.95)
    }
    
    p_marg <- tryCatch({
      # Require > 1 point per group for density
      valid_dens <- names(group_counts)[group_counts > 1]
      df_dens <- subset(df, Groups %in% valid_dens)
      ggMarginal(p, data = df_dens, type="density", groupColour=TRUE, groupFill=TRUE, size=5)
    }, error=function(e) p)
    
    png(file.path(output_dir, paste0(prefix, "_PCA_Premium.png")), width=16, height=12, units="in", res=600)
    grid::grid.draw(p_marg)
    dev.off()
  }
  
  for (ds in datasets) {
    if(!file.exists(ds$path)) next
    message(paste("\n PROCESSING:", ds$name))
    
    raw <- read.delim(ds$path, check.names=FALSE)
    feat_map <- raw[, 1:2]
    colnames(feat_map) <- c("feature", "description")
    
    feat_map <- feat_map[!duplicated(feat_map$feature), ]
    feat_map$clean_name <- sapply(feat_map$description, clean_lab_pro)
    
    if(ds$name == "KO") {
      exclude_patterns <- "uncharacterized|hypothetical|putative|transposase|^;|[pP]rotein$|^[Nn]/[Aa]$|^$"
      keep_indices <- !grepl(exclude_patterns, feat_map$clean_name, ignore.case = TRUE) &
        !grepl(exclude_patterns, feat_map$description, ignore.case = TRUE)
      feat_map <- feat_map[keep_indices, ]
      raw <- raw[raw[[1]] %in% feat_map$feature, ]
    }
    
    if(nrow(raw) < 5) { message("   Skipping: too few features after filtering."); next }
    
    abund <- as.matrix(raw[, 3:ncol(raw)])
    suppressWarnings(mode(abund) <- "numeric")
    rownames(abund) <- raw[[1]]
    abund[!is.finite(abund)] <- 0
    abund[abund < 0] <- 0
    
    common <- intersect(colnames(abund), meta$sample_name)
    if(length(common) < 3) {
      message(sprintf("   Sample Mismatch! Common: %d", length(common)))
      next
    }
    
    abund_filt <- abund[, common, drop=FALSE]
    meta_filt <- meta[match(common, meta$sample_name), ]
    
    valid_meta <- !is.na(meta_filt$Groups) & as.character(meta_filt$Groups) != "" & as.character(meta_filt$Groups) != "NA"
    if(!all(valid_meta)) {
      meta_filt <- meta_filt[valid_meta, , drop=FALSE]
      abund_filt <- abund_filt[, valid_meta, drop=FALSE]
    }
    
    valid_samples <- colSums(abund_filt) > 0
    abund_filt <- abund_filt[, valid_samples, drop=FALSE]
    meta_filt <- meta_filt[valid_samples, , drop=FALSE]
    
    common <- colnames(abund_filt)
    
    min_prev <- ifelse(ds$name == "KO", 0.25, 0.15)
    abund_filt <- abund_filt[rowSums(abund_filt > 0) >= (min_prev * ncol(abund_filt)), , drop=FALSE]
    
    vars <- apply(abund_filt, 1, var)
    abund_filt <- abund_filt[vars > 0, , drop=FALSE]
    vars <- vars[vars > 0]
    
    # Drastically reduce max features to avoid "cannot allocate vector of size 13.2 Gb" LinDA error
    max_feats <- 1500
    if(nrow(abund_filt) > max_feats) {
      abund_filt <- abund_filt[order(vars, decreasing = TRUE)[1:max_feats], , drop=FALSE]
    }
    
    final_valid <- colSums(abund_filt) > 0
    if(!all(final_valid)) {
      abund_filt <- abund_filt[, final_valid, drop=FALSE]
      meta_filt <- meta_filt[final_valid, , drop=FALSE]
      common <- colnames(abund_filt)
    }
    
    if(nrow(abund_filt) < 5) { message("   Skipping: too few features remain after all filtering."); next }
    
    prefix <- ds$name
    n_groups <- length(unique(meta_filt$Groups))
    groups_pal <- get_groups_palette(n_groups)
    
    # 1. ALPHA DIVERSITY
    message("   ... Alpha Diversity Plot")
    shannon_vals <- vegan::diversity(t(abund_filt), index = "shannon")
    div_df <- data.frame(Sample=common, Shannon=shannon_vals, Groups=meta_filt$Groups)
    
    kw_res <- kruskal.test(Shannon ~ Groups, data = div_df)
    p_format <- ifelse(kw_res$p.value < 0.001, "p < 0.001", sprintf("p = %.4f", kw_res$p.value))
    
    ap <- ggplot(div_df, aes(x=Groups, y=Shannon, fill=Groups)) + 
      geom_violin(alpha=0.6, color="black", size=0.8) + 
      geom_boxplot(width=0.15, fill="white", outlier.shape=NA, color="black", size=1.0) + 
      geom_jitter(width=0.2, alpha=0.7, size=4.5, aes(color=Groups)) +
      theme_pubclean(base_size = 18) + 
      scale_fill_manual(values=groups_pal) + scale_color_manual(values=groups_pal) +
      labs(title=paste(ds$name, "Predicted Functional Shannon Index"), 
           subtitle=paste("Comparison across Groups | Kruskal-Wallis,", p_format),
           y="Shannon Index", x=NULL) +
      theme(plot.title = element_text(hjust = 0.5, face="bold", size=26),
            plot.subtitle = element_text(hjust = 0.5, size=18, face="bold", color="#A50026"),
            axis.text.x = element_text(angle = 45, hjust = 1, face="bold", size=16),
            legend.position = "right")
    ggsave(file.path(output_dir, paste0(prefix, "_Alpha_Nature.png")), ap, width=16, height=10, dpi=600)
    
    # 2. PCA
    run_groups_pca(abund_filt, meta_filt, prefix)
    
    # 3. DIFFERENTIAL ABUNDANCE (LinDA)
    message("   ... LinDA Analysis")
    daa_res <- tryCatch({
      linda_out <- linda(abund_filt, meta_filt, formula = "~Groups", alpha = 0.05)
      out_table <- linda_out$output[[1]]
      p_col <- grep("adj", colnames(out_table), ignore.case = TRUE, value = TRUE)[1]
      lfc_col <- grep("log2FoldChange|stat", colnames(out_table), ignore.case = TRUE, value = TRUE)[1]
      res <- as.data.frame(out_table)
      res$feature <- rownames(res); res$p_adjust <- res[[p_col]]; res$log2FoldChange <- res[[lfc_col]]
      res
    }, error = function(e) { message("   LinDA failed: ", e$message); return(NULL) })
    
    if(is.null(daa_res)) {
      message("   ... Fallback: Calculating Kruskal-Wallis test for Volcano/Heatmap")
      res <- data.frame(feature = rownames(abund_filt), stringsAsFactors = FALSE)
      res$p_value <- apply(abund_filt, 1, function(x) {
        kw <- kruskal.test(x ~ factor(meta_filt$Groups))
        kw$p.value
      })
      res$p_adjust <- p.adjust(res$p_value, method = "BH")
      res$p_adjust[is.na(res$p_adjust)] <- 0.99
      
      res$log2FoldChange <- apply(abund_filt, 1, function(x) {
        grp_means <- tapply(log1p(x), factor(meta_filt$Groups), mean)
        diff <- max(grp_means, na.rm=TRUE) - min(grp_means, na.rm=TRUE)
        flag <- grp_means[1] > mean(grp_means[-1], na.rm=TRUE)
        ifelse(flag, diff, -diff)
      })
      daa_res <- res
    }
    
    if(!is.null(daa_res)) {
      write.csv(daa_res, file.path(output_dir, paste0(prefix, "_DAA_Results.csv")), row.names=FALSE)
      
      df_volc <- daa_res %>% left_join(feat_map, by="feature")
      df_volc$diff <- "NS"
      df_volc$diff[df_volc$p_adjust < 0.05 & df_volc$log2FoldChange > 0.5] <- "UP"
      df_volc$diff[df_volc$p_adjust < 0.05 & df_volc$log2FoldChange < -0.5] <- "DOWN"
      
      sig_candidates <- df_volc %>% filter(p_adjust < 0.05) %>% arrange(p_adjust)
      if(nrow(sig_candidates) == 0) {
        sig_candidates <- df_volc %>% arrange(p_adjust)
      }
      
      top_ids <- sig_candidates %>% head(10) %>% pull(feature)
      df_volc$label <- ifelse(df_volc$feature %in% top_ids, df_volc$clean_name, NA)
      df_volc$label <- stringr::str_wrap(df_volc$label, width = 25)
      
      vp <- ggplot(df_volc, aes(x=log2FoldChange, y=-log10(p_adjust), color=diff)) +
        geom_hline(yintercept=-log10(0.01), linetype="dashed", size=1) +
        geom_point(alpha=0.5, size=5) +
        geom_text_repel(data=subset(df_volc, !is.na(label)), aes(label=label), size=5.5, fontface="bold", box.padding=3, force=120, max.overlaps=50, max.time=2, max.iter=5000, color="black") +
        scale_color_manual(values=c("DOWN"="#313695", "NS"="#EEEEEE", "UP"="#A50026")) +
        theme_pubr(base_size = 20) + 
        labs(title=paste(ds$name, "Differential Enrichment"), 
             subtitle="Multivariate Analysis | Significance Highlighted",
             y="-log10(Adjusted P-value)", x="Log2 Fold Change") +
        theme(plot.title=element_text(hjust=0.5, face="bold", size=32), 
              plot.subtitle=element_text(hjust=0.5, face="italic", size=20),
              legend.position = "top")
      ggsave(file.path(output_dir, paste0(prefix, "_Volcano_Nature.png")), vp, width=18, height=14, dpi=600)
    }
    
    # 4. HEATMAP
    message("   ... Heatmap")
    heatmap_feats <- NULL
    heatmap_labs  <- NULL
    
    if(!is.null(daa_res)) {
      df_volc_h <- daa_res %>% left_join(feat_map, by="feature")
      sig_feats <- df_volc_h %>% filter(p_adjust < 0.05) %>% arrange(p_adjust)
      if(nrow(sig_feats) < 5) sig_feats <- df_volc_h %>% arrange(p_adjust)
      sig_feats <- head(sig_feats, 30)
      heatmap_feats <- sig_feats$feature
      heatmap_labs  <- stringr::str_wrap(sig_feats$clean_name, width = 50)
    }
    
    if(is.null(heatmap_feats) || length(heatmap_feats) < 5) {
      message("   ... Heatmap: using top variable features (Fallback)")
      feat_vars <- apply(abund_filt, 1, var)
      top_feats <- names(sort(feat_vars, decreasing = TRUE))[1:min(30, nrow(abund_filt))]
      heatmap_feats <- top_feats
      lab_df <- data.frame(feature = top_feats, stringsAsFactors = FALSE) %>% left_join(feat_map, by = "feature")
      heatmap_labs <- stringr::str_wrap(ifelse(is.na(lab_df$clean_name) | lab_df$clean_name == "", lab_df$feature, lab_df$clean_name), width = 50)
    }
    
    if(length(heatmap_feats) >= 5) {
      h_mat <- t(scale(t(log1p(abund_filt[heatmap_feats, , drop=FALSE]))))
      h_mat[!is.finite(h_mat)] <- 0
      
      active_levels <- as.character(unique(meta_filt$Groups))
      plot_pal <- get_groups_palette(length(active_levels))
      
      ha = HeatmapAnnotation(Groups = meta_filt$Groups, 
                             col = list(Groups = setNames(plot_pal, active_levels)),
                             annotation_name_side = "left",
                             annotation_name_gp = gpar(fontsize = 20, fontface = "bold"),
                             annotation_legend_param = list(Groups = list(title_gp = gpar(fontsize = 24, fontface = "bold"), labels_gp = gpar(fontsize = 20), grid_height = unit(1.2, "cm"), grid_width = unit(1.2, "cm"))))
      
      col_fun = circlize::colorRamp2(c(-3, 0, 3), c("#313695", "white", "#A50026"))
      
      png(file.path(output_dir, paste0(prefix, "_Heatmap_Premium.png")), width=24, height=18, units="in", res=600)
      h <- Heatmap(h_mat, 
                   name="Z-Score", 
                   col=col_fun, 
                   row_labels=heatmap_labs,
                   top_annotation = ha,
                   column_split = meta_filt$Groups, 
                   column_gap = unit(6, "mm"),
                   column_title = paste("Shift in Predicted", ds$name, "Features across Groups"),
                   column_title_gp = gpar(fontsize = 32, fontface = "bold"),
                   show_column_names = FALSE, 
                   row_names_side = "right",
                   row_names_max_width = unit(15, "cm"),
                   row_names_gp = gpar(fontsize=17, fontface="bold.italic"),
                   cluster_column_slices = TRUE,
                   heatmap_legend_param = list(direction="horizontal", title_position="topcenter", legend_width=unit(16, "cm"), title_gp=gpar(fontsize=24, fontface="bold"), labels_gp=gpar(fontsize=20)))
      
      draw(h, heatmap_legend_side = "bottom", annotation_legend_side = "right", padding = unit(c(40, 20, 40, 150), "mm"))
      dev.off()
    }
  }
}

message("\n PIPELINE COMPLETED MULTI-FOLDER RUN: FT, FN, TT, TN")

