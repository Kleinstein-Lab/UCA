library(dowser)
library(dplyr)

print('reading in data')
data <- airr::read_rearrangement(".../.../bcr_phylo_igblast_data_cg.tsv")
data <- filter(data, time == 250)

print('formatting clones')
clones <- formatClones(data)
saveRDS(clones, ".../.../speed/clones.rds")
clone_ids <- clones$clone_id[1:50]
clones <- filter(clones, clone_id %in% clone_ids)

# make the LH fasta files 
for(sub_size in c(25, 50)){
  clone_temp <- sampleClones(clones, sub_size)

  if(sub_size == 1){
    # get the sequence_ids and then redo the clones 
    seq_ids <- unlist(lapply(1:nrow(clone_temp), function(x){
      clone_temp$data[[x]]@data$sequence_id
    }))
    data_temp <- filter(data, sequence_id %in% seq_ids)
    clone_temp <- formatClones(data_temp, dup_singles = T, minseq = 1)
  }
  
  saveRDS(clone_temp, file.path(".../.../speed", 
                                paste0(sub_size, "_clones.rds")))
  base_dir <- path.expand(file.path(".../.../speed_table/linearham", sub_size))
  if(!dir.exists(base_dir)){
    dir.create(base_dir, recursive = T)
  }
  
  for(i in 1:nrow(clone_temp)){
    test_dir <- file.path(base_dir, i)
    if(!dir.exists(test_dir)){
      dir.create(test_dir)
    }
    sink(file.path(test_dir, "clone_id.txt"))
    cat(clone_temp$clone_id[i])
    sink()
    sub <- clone_temp[i,]
    sink(file.path(test_dir, "all_samples_airr.fasta"))
    for(j in 1:nrow(sub$data[[1]]@data)){
      seq_id <- sub$data[[1]]@data$sequence_id[j]
      seq_value <- sub$data[[1]]@data$sequence[j]
      # need to remove the trailing Ns -- LH will add it if they deem it needed
      seq_value <- strsplit(seq_value, "")[[1]]
      test <- seq_value[(length(seq_value)-2):length(seq_value)]
      if("N" %in% test){
        cut_l <- length(which(test == "N"))
        seq_value <- seq_value[1:(length(seq_value) - cut_l)]
      }  
      seq_value <- paste0(seq_value, collapse = "")
      cat(">", seq_id, "\n", seq_value, "\n", sep = "")
    }
    sink()
  }
}
