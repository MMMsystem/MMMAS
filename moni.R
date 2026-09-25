# ============================================================
# 真实种质库SSR模拟数据生成器（精简版）
# 输出: SampleID + 30个SSR基因型（缺失值=NA）
# 规模: 50, 100, 500, 1000, 5000, 10000, 50000, 100000
# 关系: 父母子、父子、母子、祖孙、远缘、全同胞、半同胞、克隆、开放授粉
# ============================================================

OUTPUT_DIR <- "E:/moni"
if (!dir.exists(OUTPUT_DIR)) dir.create(OUTPUT_DIR, recursive = TRUE)

library(data.table)

# SSR参数（30个标记）
SSR_PARAMS <- list(
  n_markers = 30,
  alleles_per_locus = c(18, 22, 15, 20, 25, 12, 19, 16, 21, 14, 
                        23, 17, 24, 13, 20, 18, 16, 22, 19, 17,
                        15, 21, 14, 26, 11, 20, 18, 24, 13, 22),
  base_sizes = c(100, 150, 200, 120, 180, 130, 160, 140, 190, 110,
                 170, 125, 195, 135, 165, 145, 155, 175, 185, 115,
                 105, 165, 125, 205, 140, 170, 150, 190, 120, 200),
  missing_rate = 0.03,
  mutation_rate = 0.001
)

safe_sample <- function(x, size, replace = FALSE, prob = NULL) {
  if (length(x) == 0 || size == 0) return(integer(0))
  if (length(x) == 1) return(rep(x, size))
  if (length(x) < size && !replace) size <- length(x)
  return(sample(x, size, replace = replace, prob = prob))
}

init_allele_pools <- function(params) {
  lapply(1:params$n_markers, function(m) {
    n_alleles <- params$alleles_per_locus[m]
    base <- params$base_sizes[m]
    step <- ifelse(m %% 2 == 1, 2, 4)
    alleles <- seq(base, by = step, length.out = n_alleles)
    freq <- rgamma(n_alleles, shape = 1.2, scale = 1)
    freq <- freq / sum(freq)
    list(alleles = alleles, freq = freq)
  })
}

generate_population_batch <- function(n, pop_type, origin, allele_pools, params, seed_val) {
  if (n <= 0) return(matrix(NA_character_, nrow = 0, ncol = params$n_markers))
  set.seed(seed_val)
  n_markers <- params$n_markers
  geno <- matrix(NA_character_, nrow = n, ncol = n_markers)
  for (m in 1:n_markers) {
    alleles <- allele_pools[[m]]$alleles
    freq <- allele_pools[[m]]$freq
    if (pop_type == "Wild") {
      freq <- rgamma(length(alleles), shape = 0.6, scale = 1)
      freq <- freq / sum(freq)
    } else if (pop_type == "Related") {
      freq <- rgamma(length(alleles), shape = 0.9, scale = 1)
      freq <- freq / sum(freq)
    } else if (origin == "China") {
      freq <- freq * rgamma(length(freq), shape = 2, scale = 1)
      freq <- freq / sum(freq)
    } else if (origin == "Europe") {
      freq <- freq * rgamma(length(freq), shape = 1.5, scale = 1)
      freq <- freq / sum(freq)
    }
    a1 <- sample(alleles, n, replace = TRUE, prob = freq)
    a2 <- sample(alleles, n, replace = TRUE, prob = freq)
    for (i in 1:n) geno[i, m] <- paste(sort(c(a1[i], a2[i])), collapse = "/")
  }
  if (params$missing_rate > 0) {
    missing_mask <- matrix(runif(n * n_markers) < params$missing_rate, nrow = n)
    geno[missing_mask] <- NA_character_
  }
  return(geno)
}

mendelian_inherit <- function(p1_geno, p2_geno, allele_pools, m, params) {
  if (is.na(p1_geno) || is.na(p2_geno)) return(NA_character_)
  p1_alleles <- as.numeric(strsplit(as.character(p1_geno), "/")[[1]])
  p2_alleles <- as.numeric(strsplit(as.character(p2_geno), "/")[[1]])
  if (any(is.na(p1_alleles)) || any(is.na(p2_alleles))) return(NA_character_)
  pool <- allele_pools[[m]]$alleles
  mutate <- function(allele, pool) {
    if (runif(1) < params$mutation_rate) {
      idx <- which(pool == allele)
      if (length(idx) > 0 && runif(1) < 0.7) {
        new_idx <- max(1, min(length(pool), idx[1] + sample(c(-1, 1), 1)))
        return(pool[new_idx])
      }
      return(safe_sample(pool, 1))
    }
    return(allele)
  }
  a1 <- mutate(safe_sample(p1_alleles, 1), pool)
  a2 <- mutate(safe_sample(p2_alleles, 1), pool)
  return(paste(sort(c(a1, a2)), collapse = "/"))
}

generate_germplasm <- function(n_total, params, pop_id = 1) {
  set.seed(42 + n_total + pop_id * 1000)
  allele_pools <- init_allele_pools(params)
  n_markers <- params$n_markers
  max_size <- n_total * 2
  geno_matrix <- matrix(NA_character_, nrow = max_size, ncol = n_markers)
  sample_ids <- character(max_size)
  current_idx <- 0
  family_counter <- 0
  
  add <- function(geno_data, prefix, origin) {
    n_add <- nrow(geno_data)
    if (n_add <= 0) return()
    idx_start <- current_idx + 1
    idx_end <- current_idx + n_add
    geno_matrix[idx_start:idx_end, ] <<- geno_data
    sample_ids[idx_start:idx_end] <<- sprintf("G%06d_%s_%s", idx_start:idx_end, prefix, origin)
    current_idx <<- idx_end
  }
  
  # 1. 基础群体
  n_cultivar <- round(n_total * 0.55)
  n_wild <- round(n_total * 0.15)
  n_related <- round(n_total * 0.10)
  n_reserved <- n_total - n_cultivar - n_wild - n_related
  
  n_china <- round(n_cultivar * 0.35)
  n_europe <- round(n_cultivar * 0.25)
  n_central_asia <- round(n_cultivar * 0.15)
  n_america <- round(n_cultivar * 0.15)
  n_japan <- n_cultivar - n_china - n_europe - n_central_asia - n_america
  
  pop_defs <- list(
    list(n = n_china, type = "Cultivar", origin = "China"),
    list(n = n_europe, type = "Cultivar", origin = "Europe"),
    list(n = n_central_asia, type = "Cultivar", origin = "CentralAsia"),
    list(n = n_america, type = "Cultivar", origin = "America"),
    list(n = n_japan, type = "Cultivar", origin = "JapanKorea"),
    list(n = n_wild, type = "Wild", origin = "Unknown"),
    list(n = n_related, type = "Related", origin = "Unknown")
  )
  
  for (i in seq_along(pop_defs)) {
    pop <- pop_defs[[i]]
    if (pop$n > 0) {
      geno <- generate_population_batch(pop$n, pop$type, pop$origin, allele_pools, params, 
                                        seed_val = n_total + i * 100)
      add(geno, pop$type, pop$origin)
    }
  }
  base_end <- current_idx
  if (base_end == 0) base_end <- 1
  
  # 2. 父母子
  n_trios <- round(n_reserved * 0.25)
  if (n_trios > 0 && base_end >= 2) {
    for (i in 1:n_trios) {
      if (current_idx >= n_total) break
      cult_idx <- which(grepl("Cultivar", sample_ids[1:base_end]))
      if (length(cult_idx) < 2) break
      parents <- safe_sample(cult_idx, 2)
      family_counter <- family_counter + 1
      child_geno <- sapply(1:n_markers, function(m) {
        mendelian_inherit(geno_matrix[parents[1], m], geno_matrix[parents[2], m], allele_pools, m, params)
      })
      add(matrix(child_geno, nrow = 1), "Trio", "Family")
    }
  }
  
  # 3. 父子
  n_fc <- round(n_reserved * 0.10)
  if (n_fc > 0 && base_end >= 1) {
    for (i in 1:n_fc) {
      if (current_idx >= n_total) break
      dad_idx <- which(grepl("Cultivar", sample_ids[1:base_end]))
      if (length(dad_idx) == 0) break
      dad <- safe_sample(dad_idx, 1)
      mom_geno <- generate_population_batch(1, "Unknown", "Unknown", allele_pools, params, seed_val = n_total + i + 2000)
      family_counter <- family_counter + 1
      child_geno <- sapply(1:n_markers, function(m) {
        mendelian_inherit(geno_matrix[dad, m], mom_geno[1, m], allele_pools, m, params)
      })
      add(matrix(child_geno, nrow = 1), "FatherChild", "Family")
    }
  }
  
  # 4. 母子
  n_mc <- round(n_reserved * 0.10)
  if (n_mc > 0 && base_end >= 1) {
    for (i in 1:n_mc) {
      if (current_idx >= n_total) break
      mom_idx <- which(grepl("Cultivar", sample_ids[1:base_end]))
      if (length(mom_idx) == 0) break
      mom <- safe_sample(mom_idx, 1)
      dad_geno <- generate_population_batch(1, "Unknown", "Unknown", allele_pools, params, seed_val = n_total + i + 3000)
      family_counter <- family_counter + 1
      child_geno <- sapply(1:n_markers, function(m) {
        mendelian_inherit(geno_matrix[mom, m], dad_geno[1, m], allele_pools, m, params)
      })
      add(matrix(child_geno, nrow = 1), "MotherChild", "Family")
    }
  }
  
  # 5. 祖孙
  n_gp <- round(n_reserved * 0.10)
  if (n_gp > 0 && base_end >= 2) {
    for (i in 1:n_gp) {
      if (current_idx >= n_total) break
      cult_idx <- which(grepl("Cultivar", sample_ids[1:base_end]))
      if (length(cult_idx) < 2) break
      gp <- safe_sample(cult_idx, 2)
      family_counter <- family_counter + 1
      dad_geno <- sapply(1:n_markers, function(m) {
        mendelian_inherit(geno_matrix[gp[1], m], geno_matrix[gp[2], m], allele_pools, m, params)
      })
      add(matrix(dad_geno, nrow = 1), "GrandParent_Parent", "Family")
      dad_idx <- current_idx
      mom_geno <- generate_population_batch(1, "Cultivar", "Europe", allele_pools, params, seed_val = n_total + i + 4000)
      child_geno <- sapply(1:n_markers, function(m) {
        mendelian_inherit(geno_matrix[dad_idx, m], mom_geno[1, m], allele_pools, m, params)
      })
      add(matrix(child_geno, nrow = 1), "GrandChild", "Family")
    }
  }
  
  # 6. 远缘
  n_dist <- round(n_reserved * 0.15)
  if (n_dist > 0 && base_end >= 2) {
    for (i in 1:n_dist) {
      if (current_idx >= n_total) break
      cult_idx <- which(grepl("Cultivar", sample_ids[1:base_end]))
      if (length(cult_idx) < 2) break
      p1 <- safe_sample(cult_idx, 1)
      p2 <- safe_sample(cult_idx, 1)
      attempts <- 0
      while (attempts < 20) {
        ori1 <- strsplit(sample_ids[p1], "_")[[1]][3]
        ori2 <- strsplit(sample_ids[p2], "_")[[1]][3]
        if (ori1 != ori2) break
        p2 <- safe_sample(cult_idx, 1)
        attempts <- attempts + 1
      }
      if (attempts < 20) {
        family_counter <- family_counter + 1
        child_geno <- sapply(1:n_markers, function(m) {
          mendelian_inherit(geno_matrix[p1, m], geno_matrix[p2, m], allele_pools, m, params)
        })
        add(matrix(child_geno, nrow = 1), "Distant", "Cross")
      }
    }
  }
  
  # 7. 全同胞
  n_fs <- round(n_reserved * 0.10 / 3)
  if (n_fs > 0 && base_end >= 2) {
    for (i in 1:n_fs) {
      if (current_idx >= n_total) break
      cult_idx <- which(grepl("Cultivar", sample_ids[1:base_end]))
      if (length(cult_idx) < 2) break
      parents <- safe_sample(cult_idx, 2)
      family_counter <- family_counter + 1
      for (j in 1:3) {
        if (current_idx >= n_total) break
        child_geno <- sapply(1:n_markers, function(m) {
          mendelian_inherit(geno_matrix[parents[1], m], geno_matrix[parents[2], m], allele_pools, m, params)
        })
        add(matrix(child_geno, nrow = 1), "FullSib", "Family")
      }
    }
  }
  
  # 8. 半同胞
  n_hs <- round(n_reserved * 0.05)
  if (n_hs > 0 && base_end >= 1) {
    for (i in 1:n_hs) {
      if (current_idx >= n_total) break
      dad_idx <- which(grepl("Cultivar", sample_ids[1:base_end]))
      if (length(dad_idx) == 0) break
      dad <- safe_sample(dad_idx, 1)
      mom1 <- generate_population_batch(1, "Unknown", "Unknown", allele_pools, params, seed_val = n_total + i + 5000)
      mom2 <- generate_population_batch(1, "Unknown", "Unknown", allele_pools, params, seed_val = n_total + i + 6000)
      family_counter <- family_counter + 1
      child1 <- sapply(1:n_markers, function(m) mendelian_inherit(geno_matrix[dad, m], mom1[1, m], allele_pools, m, params))
      add(matrix(child1, nrow = 1), "HalfSib", "Family")
      if (current_idx >= n_total) break
      child2 <- sapply(1:n_markers, function(m) mendelian_inherit(geno_matrix[dad, m], mom2[1, m], allele_pools, m, params))
      add(matrix(child2, nrow = 1), "HalfSib", "Family")
    }
  }
  
  # 9. 开放授粉
  n_op <- n_total - current_idx
  if (n_op > 0 && base_end >= 1) {
    mom_idx <- which(grepl("Cultivar", sample_ids[1:base_end]))
    if (length(mom_idx) > 0) {
      for (i in 1:n_op) {
        if (current_idx >= n_total) break
        mom <- safe_sample(mom_idx, 1)
        dad_geno <- generate_population_batch(1, "Unknown", "Unknown", allele_pools, params, seed_val = n_total + i + 7000)
        family_counter <- family_counter + 1
        child_geno <- sapply(1:n_markers, function(m) {
          mendelian_inherit(geno_matrix[mom, m], dad_geno[1, m], allele_pools, m, params)
        })
        add(matrix(child_geno, nrow = 1), "OpenPollinated", "Family")
      }
    }
  }
  
  # 10. 克隆
  n_clones <- min(round(n_total * 0.02), max(5, round(n_total * 0.01)))
  if (n_clones > 0 && current_idx > 0) {
    for (i in 1:n_clones) {
      if (current_idx >= n_total) break
      clone_from <- safe_sample(1:current_idx, 1)
      type_str <- strsplit(sample_ids[clone_from], "_")[[1]][2]
      ori_str <- strsplit(sample_ids[clone_from], "_")[[1]][3]
      add(geno_matrix[clone_from, , drop = FALSE], paste0("Clone_", type_str), ori_str)
    }
  }
  
  # 整理输出（仅SampleID + 30个SSR）
  final_n <- current_idx
  dt <- as.data.table(geno_matrix[1:final_n, , drop = FALSE])
  setnames(dt, sprintf("SSR%02d", 1:n_markers))
  dt[, SampleID := sample_ids[1:final_n]]
  setcolorder(dt, c("SampleID", sprintf("SSR%02d", 1:n_markers)))
  return(dt)
}

run_all <- function() {
  scales <- c(50, 100, 500, 1000, 5000, 10000, 50000, 100000)
  cat("============================================================\n")
  cat("真实种质库SSR数据生成（精简版）\n")
  cat("输出: SampleID + 30个SSR基因型（缺失值=NA）\n")
  cat("============================================================\n\n")
  for (i in seq_along(scales)) {
    n <- scales[i]
    cat(sprintf(">>> [%d/%d] 生成 %s 份...", i, length(scales), format(n, big.mark = ",")))
    start <- Sys.time()
    dt <- generate_germplasm(n, SSR_PARAMS, pop_id = i)
    end <- Sys.time()
    filename <- sprintf("germplasm_%06d_ssr.csv", n)
    filepath <- file.path(OUTPUT_DIR, filename)
    fwrite(dt, filepath, row.names = FALSE, na = "NA")
    dur <- round(as.numeric(difftime(end, start, units = "secs")), 2)
    mb <- round(file.info(filepath)$size / 1024^2, 3)
    cat(sprintf(" 完成 (%s秒, %sMB, %d行)\n", dur, mb, nrow(dt)))
  }
  cat("\n✓ 全部完成！文件保存在: ", OUTPUT_DIR, "\n")
}

run_all()