# Checks that the refactored helpers in R/ give exactly the same results as the
# original loop code they replace, on randomly generated inputs.
# Run from the repository root:  Rscript tests/test_helpers_match_original.R
library(testthat)
source(here::here("R", "utils.R"))
source(here::here("R", "cnv_helpers.R"))
suppressPackageStartupMessages(library(GenomicRanges))

set.seed(1)

# ---- random multipcf-like segment tables -------------------------------------
random_test_table <- function(n_samples = 4, chroms = 1:3, values = c(-2, -1, 0, 1, 2)) {
  rows <- list()
  for (chr in chroms) {
    n <- sample(3:8, 1)
    starts <- cumsum(sample(3e6:3e7, n))
    ends <- c(starts[-1] - sample(c(1, 1, 5e5, 2e6), n - 1, replace = TRUE), starts[n] + 1e7)
    arm <- ifelse(seq_len(n) <= n / 2, "p", "q")
    rows[[length(rows) + 1]] <- data.frame(chrom = chr, arm = arm, start.pos = starts,
                                           end.pos = ends, n.probes = 10)
  }
  t <- do.call(rbind, rows)
  calls <- matrix(sample(values, nrow(t) * n_samples, replace = TRUE, prob = c(1, 2, 6, 2, 1)),
                  nrow(t))
  # make runs of identical rows so merging happens
  dup <- sample(seq_len(nrow(t) - 1), nrow(t) %/% 2)
  for (d in dup) calls[d + 1, ] <- calls[d, ]
  colnames(calls) <- paste0("X1234_DCIS", seq_len(n_samples), ".locap3")
  cbind(t, calls)
}

# ---- original code, copied verbatim from the scripts (wrapped in functions) --
orig_discretize <- function(test) {
  for (i in 1:nrow(test)){
    for (j in 6:ncol(test)){
      if (test[i,j] >= log2(2.25/2) & test[i,j] < log2(2.5/2)) {
        test[i,j] <- 1
      }
      else if (test[i,j] >= log2(2.5/2)) {
        test[i,j] <- 2
      }
      else if (test[i,j] < log2(1.75/2) & test[i,j] >= log2(1.5/2)) {
        test[i,j] <- -1
      }
      else if (test[i,j] < log2(1.5/2)) {
        test[i,j] <- -2
      }
      else {
        test[i,j] <- 0
      }
    }
  }
  test
}
orig_merge_her2 <- function(test) {
  i=1;
  while(i<nrow(test)) {
    if (all(test[i,6:ncol(test)]==test[i+1,6:ncol(test)]) & test$chrom[i]==test$chrom[i+1] & test$arm[i]==test$arm[i+1] &
        (abs(test$end.pos[i]+1) - test$start.pos[i+1]) <= 1000000) {
      test$end.pos[i]=test$end.pos[i+1]
      test = test[-(i+1),];
      i=i-1;
    }
    i=i+1
  }
  test
}
orig_merge_mibc <- function(test) {
  i=1;
  while(i<nrow(test)) {
    if (all(test[i,6:ncol(test)]==test[i+1,6:ncol(test)]) & test$chrom[i]==test$chrom[i+1] &
        (test$end.pos[i]+1)==test$start.pos[i+1]) {
      test$end.pos[i]=test$end.pos[i+1]
      test = test[-(i+1),];
      i=i-1;
    }
    i=i+1
  }
  test
}
orig_noise_filter <- function(test.table) {
  final_noise_CN <- list()
  final_noise_CN[[1]] <- test.table[[1]][, 6:ncol(test.table[[1]])]
  final_noise_CN[[2]] <- data.frame()
  final_noise_CN[[3]] <- data.frame()
  for (i in 1:nrow(test.table[[1]])){
    segment <- GRanges(seqnames=paste0("chr",as.character(test.table[[1]]$chrom[i])),
                   ranges=IRanges(start=test.table[[1]]$start.pos[i], end=test.table[[1]]$end.pos[i]))
    seg_length = test.table[[1]]$end.pos[i] - test.table[[1]]$start.pos[i]
    for (k in 6:ncol(test.table[[1]])){
      for (j in 2:3){
        abberant.segs = test.table[[j]][which(test.table[[j]]$chrom==test.table[[1]]$chrom[i]), c((1:5),k)]
        if(nrow(abberant.segs) > 0){
          abberant.segs = GRanges(seqnames=paste0("chr",as.character(abberant.segs$chrom)),
                                 ranges=IRanges(start=abberant.segs$start.pos, end=abberant.segs$end.pos),
                                 CN=abberant.segs[, ncol(abberant.segs)])
          overlaps = findOverlaps(segment, abberant.segs)
          widths = width(pintersect(segment[queryHits(overlaps)],
                                abberant.segs[subjectHits(overlaps)]))
          no.overlap = abs(seg_length - sum(widths) + 1)
          final_noise_CN[[j]][i,k-5] = signif(sum(widths*abberant.segs$CN[subjectHits(overlaps)])/seg_length, digits = 0)
        }
      }
    }
  }
  tree.input.raw = matrix(0, nrow=nrow(final_noise_CN[[1]]), ncol=ncol(final_noise_CN[[1]]))
  for (i in 1:nrow(final_noise_CN[[1]])){
    for (j in 1:ncol(final_noise_CN[[1]])){
      to.compare <- c(final_noise_CN[[1]][i,j], final_noise_CN[[2]][i,j], final_noise_CN[[3]][i,j])
      if (to.compare[1]==0){
        tree.input.raw[i,j] = 0
      }
      else if (length(which(to.compare!=0))>1 & (all(to.compare[which(to.compare!=0)]>0) | all(to.compare[which(to.compare!=0)]<0)) ){
        tree.input.raw[i,j] = final_noise_CN[[1]][i,j]
      }
      else {
        tree.input.raw[i,j] = 0
      }
    }
  }
  cn.input = cbind(test.table[[1]][,1:5], tree.input.raw)
  colnames(cn.input)[6:ncol(cn.input)] = sub("-locap3", "", gsub("\\.", "-", sapply(colnames(test.table[[1]])[6:ncol(test.table[[1]])], function(x) sub("X","",x))))
  cn.input
}
orig_singleton <- function(cn.input) {
  cn.call <- cn.input[, -(1:5)]
  colnames(cn.call) <- sub("X", "", colnames(cn.call))
  for (i in 1:nrow(cn.call)){
    if (length(which(cn.call[i,]>0)) == 1) {
      cn.call[i, (which(cn.call[i,]>0))] <- 0
    }
    if  (length(which(cn.call[i,]<0)) == 1) {
      cn.call[i, (which(cn.call[i,]<0))] <- 0
    }
  }
  cbind(cn.input[,1:5], cn.call)
}
orig_edges <- function(treeRatchet) {
  class(treeRatchet$edge) <- "character"
  edge_matrix = treeRatchet$edge
  to.replace = as.character(1:length(treeRatchet$tip.label))
  for (i in 1:ncol(edge_matrix)) {
    for (j in 1:nrow(edge_matrix)) {
      if (edge_matrix[j,i] %in% to.replace) {
        edge_matrix[j,i] =
          treeRatchet$tip.label[as.numeric(which(edge_matrix[j,i]==to.replace))]
      }
    }
  }
  data.frame(source=edge_matrix[,1], target=edge_matrix[,2])
}
orig_collapse <- function(cn.files) {
  cn.files.comb <- cn.files
  for (i in 1:length(cn.files)){
    j=1;
    while(j<nrow(cn.files.comb[[i]])) {
      if ( cn.files.comb[[i]]$chrom[j]==cn.files.comb[[i]]$chrom[j+1] & cn.files.comb[[i]]$arm[j]==cn.files.comb[[i]]$arm[j+1] ) {
        cn.files.comb[[i]]$end.pos[j]=cn.files.comb[[i]]$end.pos[j+1]
        cn.files.comb[[i]] = cn.files.comb[[i]][-(j+1),];
        j=j-1;
      }
      j=j+1
    }
  }
  round2 = function(x, n) {
    posneg = sign(x)
    z = abs(x)*10^n
    z = z + 0.5
    z = trunc(z)
    z = z/10^n
    z*posneg
  }
  for (i in 1:length(cn.files)){
    j=1;
    while(j+1<nrow(cn.files.comb[[i]])) {
      if ( (as.integer(rownames(cn.files.comb[[i]])[j+1]) - as.integer(rownames(cn.files.comb[[i]])[j])) > 1 ) {
        begin=which(rownames(cn.files[[i]])==rownames(cn.files.comb[[i]])[j])
        end=which(rownames(cn.files[[i]])==rownames(cn.files.comb[[i]])[j+1])-1
        cn.files.comb[[i]][j,6:ncol(cn.files.comb[[i]])]=round2(crossprod(as.matrix( (cn.files[[i]][begin:end,4]) - (cn.files[[i]][begin:end,3]) ), as.matrix(cn.files[[i]][begin:end, 6:ncol(cn.files[[i]])]))/((cn.files[[i]][end,4]) - (cn.files[[i]][begin,3])), 0)
      }
      j=j+1
    }
  }
  cn.files.comb
}

# ---- tests --------------------------------------------------------------------
for (rep in 1:25) {
  tt <- random_test_table()
  logr <- tt; logr[, 6:ncol(logr)] <- matrix(rnorm(nrow(tt) * 4, sd = 0.3), nrow(tt))

  test_that("discretize_cn matches the original if/else loop", {
    new <- logr; for (j in 6:ncol(new)) new[, j] <- discretize_cn(new[, j])
    expect_equal(new, orig_discretize(logr))
  })

  test_that("merge_adjacent_segments matches both original loops", {
    expect_equal(merge_adjacent_segments(tt, "same_arm"), orig_merge_her2(tt))
    adj <- tt; adj$start.pos[-1] <- ifelse(runif(nrow(adj) - 1) < 0.6, adj$end.pos[-nrow(adj)] + 1, adj$start.pos[-1])
    expect_equal(merge_adjacent_segments(adj, "adjacent"), orig_merge_mibc(adj))
  })

  test_that("filter_cn_with_noise matches the original noise filter", {
    noisy <- lapply(1:2, function(k) {
      x <- random_test_table(chroms = sample(1:3, sample(2:3, 1)))
      x
    })
    tables <- c(list(tt), noisy)
    new <- filter_cn_with_noise(tables)
    old <- orig_noise_filter(tables)
    expect_equal(unname(as.matrix(new[, -(1:5)])), unname(as.matrix(old[, -(1:5)])))
    expect_equal(colnames(new), colnames(old))
  })

  test_that("filter_singleton_cnvs matches the original", {
    expect_equal(filter_singleton_cnvs(tt), orig_singleton(tt))
  })

  test_that("collapse_to_arms matches the original", {
    x <- tt; rownames(x) <- as.character(seq_len(nrow(x)))
    expect_equal(collapse_to_arms(x), orig_collapse(list(x))[[1]])
  })
}

test_that("tree_edges matches the original edge relabelling", {
  for (n in 3:12) {
    tips <- paste0("s", seq_len(n))
    # random rooted binary tree in ape's edge format
    edge <- matrix(integer(0), 0, 2); avail <- seq_len(n); nxt <- n + 1
    nodes <- c()
    while (length(avail) > 1) {
      pick <- sample(avail, 2); edge <- rbind(edge, c(nxt, pick[1]), c(nxt, pick[2]))
      avail <- c(setdiff(avail, pick), nxt); nxt <- nxt + 1
    }
    tree <- list(edge = edge, tip.label = tips)
    expect_equal(tree_edges(tree), orig_edges(tree))
  }
})

test_that("sample_order matches the original $id idiom", {
  for (k in 1:20) {
    pd <- data.frame(type = sample(c("DCIS_noamp", "DCIS_int", "DCIS_amp", "other"), 30, TRUE),
                     patient.id = sample(c("p1", "p2", "p3", "p5", "p9", "p10"), 30, TRUE))
    type_order <- c("DCIS_noamp", "DCIS_int", "DCIS_amp")
    patient_order <- c("p1", "p2", "p3", "p5", "p9", "p10")
    pd$id <- 1:nrow(pd)
    pd2 <- pd
    pd2$type <- ordered(pd2$type, type_order)
    pd2$patient.id <- ordered(pd2$patient.id, patient_order)
    xx <- pd2[with(pd2, order(type, patient.id)), ]
    expect_equal(sample_order(pd, "type", type_order, "patient.id", patient_order), xx$id)
  }
})

test_that("without_cols behaves like x[, -idx] but keeps everything for empty idx", {
  m <- matrix(1:20, 4)
  expect_equal(without_cols(m, c(2, 4)), m[, -c(2, 4)])
  expect_equal(without_cols(m, integer(0)), m)
})

cat("All equivalence checks passed.\n")

# ---- FISH helpers ---------------------------------------------------------------
source(here::here("R", "fish_helpers.R"))

orig_fish_posterior <- function(nc_table, amp_table) {
  priorP <- c(0.5, 0.5)
  marginP <- rep(0, 11)
  prob_list <- list(nc_table, amp_table)
  for (n in 0:10){
    P <- 0
    for (i in 1:length(prob_list)){
      if (n %in% prob_list[[i]]$signal){
        P <- prob_list[[i]][n,3] * priorP[i]
      }
      else{
        P <- 0
      }
      marginP[n] <- marginP[n] + P
    }
  }
  marginP[10] <- 0.000000001
  marginP <- round(marginP/sum(marginP), digits = 8)
  prob.density <- Reduce(function(x,y) {merge(x, y, by = "signal", all = TRUE)}, list(nc_table, amp_table))
  colnames(prob.density) <- c("signal", "nc_counts", "nc_prob", "amp_counts", "amp_prob")
  prob.density[is.na(prob.density)] <- 0
  postP <- data.frame(signal <- seq(0,10), nc <- rep(0,11), amp <- rep(0,11))
  colnames(postP) <- c("signal", "nc", "amp")
  for (n in 0:10){
    postP$nc[n+1] <- round(prob.density$nc_prob[which(prob.density$signal==n)] * priorP[1] /marginP[n+1], digits = 2)
    postP$amp[n+1] <- round(prob.density$amp_prob[which(prob.density$signal==n)] * priorP[2] /marginP[n+1], digits = 2)
  }
  postP$nc[is.na(postP$nc)] <- 0
  postP
}
orig_signal_table <- function(green) {
  t <- data.frame(signal=seq(0,10), counts=as.numeric(0), probability=as.numeric(0))
  for (i in 1:nrow(t)) t$counts[i] <- length(which(green==t$signal[i]))
  for (i in 1:nrow(t)) t$probability[i] <- round(t$counts[i]/colSums(t)[2], digits = 2)
  t
}

test_that("FISH signal tables and posterior match the original", {
  for (k in 1:20) {
    g_nc <- sample(0:8, 400, TRUE, prob = c(1, 3, 8, 5, 3, 1, .5, .2, .1))
    g_amp <- sample(0:10, 400, TRUE)
    nc <- signal_table(g_nc); amp <- signal_table(g_amp)
    expect_equal(nc, orig_signal_table(g_nc))
    expect_equal(amp, orig_signal_table(g_amp))
    new <- posterior_table(nc, amp, c(0.5, 0.5), marginal_as_published(list(nc, amp), c(0.5, 0.5)))
    expect_equal(new, orig_fish_posterior(nc, amp))
  }
})

cat("FISH checks passed.\n")
