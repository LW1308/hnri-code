read_or_build <- function(path, builder, force = FALSE){
  if(!force && file.exists(path)){
    message("Reading cached file: ", path)
    return(readRDS(path))
  }
  message("Building and saving: ", path)
  obj <- builder()
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(obj, path)
  obj
}
