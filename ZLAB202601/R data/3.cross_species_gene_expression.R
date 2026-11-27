# ==========================================================
# 1. Environment setup and font loading
# ==========================================================
library(ggplot2)
library(tidyr)
library(dplyr)
library(stringr)
library(patchwork)
library(showtext)
library(Cairo)

# Load the Arial font
font_add(family = "Arial", regular = "arial.ttf")
showtext_auto()

# Set the working directory
setwd(
  "D:xxx"
)

species1_cpm_file <- "xxx.tsv"
species2_cpm_file <- "xxx.tsv"
gene_list_file <- "xxx.tsv"
output_dir <- "cross_species_notch_gene"

species1_name <- "T. corticale"
species2_name <- "P. megacephalus"

if (!dir.exists(output_dir)) {
  dir.create(output_dir)
}

# ==========================================================
# 2. Data loading
# ==========================================================
s1_cpm <- read.delim(
  species1_cpm_file,
  header = TRUE,
  check.names = FALSE
)

s2_cpm <- read.delim(
  species2_cpm_file,
  header = TRUE,
  check.names = FALSE
)

gene_list <- read.delim(
  gene_list_file,
  header = FALSE,
  stringsAsFactors = FALSE
)

colnames(gene_list) <- "gene_name"

get_meta <- function(df, s_name) {
  data.frame(
    Sample = colnames(df)[-c(1, 2)]
  ) %>%
    mutate(
      Species = s_name,
      Stage = factor(
        case_when(
          grepl("tad", Sample, ignore.case = TRUE) ~ "tad",
          grepl("2L", Sample, ignore.case = TRUE) ~ "2L",
          grepl("4L", Sample, ignore.case = TRUE) ~ "4L",
          grepl("adult", Sample, ignore.case = TRUE) ~ "adult",
          TRUE ~ NA_character_
        ),
        levels = c("tad", "2L", "4L", "adult")
      ),
      Tissue = case_when(
        grepl("dorsal", Sample, ignore.case = TRUE) ~ "Dorsal skin",
        grepl("ventral", Sample, ignore.case = TRUE) ~ "Ventral skin",
        TRUE ~ NA_character_
      )
    )
}

all_meta <- rbind(
  get_meta(s1_cpm, species1_name),
  get_meta(s2_cpm, species2_name)
)

# ==========================================================
# 3. Single-gene plotting function
# Species labels above the subplots have been removed
# ==========================================================
plot_single_gene <- function(
    g_name,
    s1_id,
    s2_id,
    s1_expr,
    s2_expr) {
  df1 <- data.frame(
    Sample = names(s1_expr),
    Expression = as.numeric(s1_expr),
    Species = species1_name
  )

  df2 <- data.frame(
    Sample = names(s2_expr),
    Expression = as.numeric(s2_expr),
    Species = species2_name
  )

  plot_df <- rbind(df1, df2) %>%
    left_join(
      all_meta,
      by = c("Sample", "Species")
    ) %>%
    filter(
      !is.na(Stage),
      !is.na(Tissue)
    )

  plot_df$Species <- factor(
    plot_df$Species,
    levels = c(species1_name, species2_name)
  )

  spec_colors <- c("#FF6B35", "#2E86AB")
  names(spec_colors) <- c(species1_name, species2_name)

  p <- ggplot(
    plot_df,
    aes(
      x = Stage,
      y = Expression,
      color = Species,
      linetype = Tissue,
      group = interaction(Species, Tissue)
    )
  ) +
    facet_wrap(
      ~ Species,
      ncol = 1,
      scales = "free_y"
    ) +
    theme_bw() +
    geom_jitter(
      aes(shape = Tissue),
      width = 0.1,
      alpha = 0.3,
      size = 3
    ) +
    stat_summary(
      fun = mean,
      geom = "line",
      linewidth = 1.8
    ) +
    stat_summary(
      fun = mean,
      geom = "point",
      aes(shape = Tissue),
      size = 5
    ) +
    scale_color_manual(values = spec_colors) +
    scale_linetype_manual(
      values = c(
        "Dorsal skin" = "solid",
        "Ventral skin" = "dashed"
      )
    ) +
    scale_shape_manual(
      values = c(
        "Dorsal skin" = 16,
        "Ventral skin" = 17
      )
    ) +
    guides(
      color = guide_legend(order = 1),
      shape = guide_legend(order = 2),
      linetype = guide_legend(order = 2)
    ) +
    labs(
      title = g_name,
      x = "Stage",
      y = "logCPM"
    ) +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      text = element_text(family = "Arial"),
      plot.title = element_text(
        hjust = 0.5,
        size = 25,
        face = "bold.italic"
      ),

      # --- Modification: remove the species-name facet strip ---
      strip.text = element_blank(),
      strip.background = element_blank(),

      axis.title = element_text(
        size = 21,
        face = "bold"
      ),
      axis.text.x = element_text(
        size = 19,
        color = "black",
        face = "bold"
      ),
      axis.text.y = element_text(
        size = 17,
        color = "black"
      ),
      panel.border = element_rect(
        linewidth = 1.5,
        fill = NA
      ),
      legend.position = "none"
    )

  return(p)
}

# ==========================================================
# 4. Generate individual plots in a loop
# ==========================================================
plot_list <- list()

for (i in 1:nrow(gene_list)) {
  target <- gene_list$gene_name[i]

  idx1 <- which(s1_cpm[, 2] == target)
  idx2 <- which(s2_cpm[, 2] == target)

  if (length(idx1) > 0 && length(idx2) > 0) {
    plot_list[[target]] <- plot_single_gene(
      target,
      s1_cpm[idx1[1], 1],
      s2_cpm[idx2[1], 1],
      s1_cpm[idx1[1], -c(1, 2)],
      s2_cpm[idx2[1], -c(1, 2)]
    )
  }
}

# ==========================================================
# 5. Export logic
# ==========================================================
if (length(plot_list) > 0) {
  n <- length(plot_list)

  # Determine the dynamic layout
  if (n == 4) {
    ncol_val <- 2
  } else if (n <= 3) {
    ncol_val <- n
  } else if (n <= 12) {
    ncol_val <- 3
  } else {
    ncol_val <- 4
  }

  grid_w <- 12
  unit_w <- grid_w / ncol_val
  letters_map <- LETTERS[1:n]

  design_str <- ""
  full_rows <- floor(n / ncol_val)
  leftover <- n %% ncol_val

  for (r in 1:full_rows) {
    row_chars <- ""

    for (c in 1:ncol_val) {
      row_chars <- paste0(
        row_chars,
        paste(
          rep(
            letters_map[(r - 1) * ncol_val + c],
            unit_w
          ),
          collapse = ""
        )
      )
    }

    design_str <- paste0(
      design_str,
      row_chars,
      "\n"
    )
  }

  if (leftover > 0) {
    pad <- (grid_w - (leftover * unit_w)) / 2
    row_chars <- paste(
      rep("#", floor(pad)),
      collapse = ""
    )

    for (k in 1:leftover) {
      row_chars <- paste0(
        row_chars,
        paste(
          rep(
            letters_map[full_rows * ncol_val + k],
            unit_w
          ),
          collapse = ""
        )
      )
    }

    row_chars <- paste0(
      row_chars,
      paste(
        rep("#", ceiling(pad)),
        collapse = ""
      )
    )

    design_str <- paste0(
      design_str,
      row_chars,
      "\n"
    )
  }

  names(plot_list) <- letters_map

  combined_big_plot <- wrap_plots(
    plot_list,
    design = design_str
  ) +
    plot_layout(guides = "collect") &
    theme(
      text = element_text(family = "Arial"),
      legend.position = "bottom",
      legend.box = "vertical",
      legend.spacing.y = unit(1.0, "cm"),
      legend.title = element_text(
        size = 29,
        face = "bold"
      ),
      legend.text = element_text(
        size = 27,
        face = "italic"
      ),
      legend.key.size = unit(3.0, "cm"),
      legend.key.width = unit(4.5, "cm")
    )

  final_width <- ncol_val * 8.5
  final_height <- ceiling(n / ncol_val) * 11.5

  output_file <- file.path(
    output_dir,
    "0_Final_AI_Editable_No_Strip.pdf"
  )

  showtext_auto(FALSE)

  cairo_pdf(
    output_file,
    width = final_width,
    height = final_height
  )
  print(combined_big_plot)
  dev.off()

  showtext_auto(TRUE)

  cat(
    "Export completed. Subplot species labels have been removed.\n"
  )
}
