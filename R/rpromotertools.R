#' @import data.table
#' @import rtracklayer
#' @import GenomicRanges
#' @import S4Vectors

#' Get Chromosome Sizes from FASTA or .sizes file
#'
#' @param fa_path Character string. Path to the FASTA file (.fa, .fasta, .fna) or Chromosome sizes file (.sizes).
#' @return A data.table with columns 'chr' and 'length'.
#' @export
get_chrom_sizes <- function(fa_path) {
  ext <- tolower(tools::file_ext(fa_path))
  
  if (ext %in% c("fa", "fasta", "fna")) {
    # Read FASTA using rtracklayer
    genome_info <- rtracklayer::import(fa_path)
    if (is.null(genome_info)) {
      stop("Failed to read FASTA file.")
    }
    # Convert to data.table
    dt <- data.table::data.table(
      chr = seqnames(genome_info),
      length = width(genome_info)
    )
    
  } else if (ext == "sizes") {
    # Read .sizes file
    dt <- data.table::fread(fa_path, header = FALSE, sep = "\t")
    data.table::setnames(dt, c("V1", "V2"), c("chr", "length"))
  } else {
    stop("Unsupported file format. Please use a .fa, .fasta, .fna, or .sizes file.")
  }
  
  return(dt)
}

#' Extract Gene Information from GTF
#'
#' @param gtf_path Character string. Path to the GTF file.
#' @param feature Character string. Filter by feature type (e.g., "gene").
#' @param chr Character string. Filter by chromosome name.
#' @param strand Character string. Filter by strand ("+" or "-").
#' @param gene_id Character string. Filter by gene_id.
#' @param gene_name Character string. Filter by gene_name.
#' @param gene_type Character string. Filter by gene_type.
#' @return A data.table containing filtered gene information with TSS (First) calculated.
#' @export
get_gene_infor <- function(gtf_path, feature = "gene", chr = NULL, strand = NULL, 
                          gene_id = NULL, gene_name = NULL, gene_type = NULL) {
  
  # Read GTF
  # Using data.table for speed and ease of manipulation
  gtf <- data.table::fread(gtf_path, sep = "\t", header = FALSE, fill = TRUE,
                           comment.char = "#", nrows = -1)
  data.table::setnames(gtf, c("chr", "source", "feature", "start", "end", 
                             "score", "strand", "frame", "attribute"))
  
  # Filter by feature
  gtf <- gtf[feature == feature]
  
  # Helper function to parse GTF attributes
  parse_attributes <- function(attr_str) {
    attrs <- unlist(strsplit(attr_str, ";"))
    attrs <- trimws(attrs)
    # Simple regex to extract key-value pairs
    kv <- regmatches(attrs, regexec("(\\S+)\\s+\"([^\"]+)\"", attrs))
    result <- sapply(kv, function(x) if(length(x) > 1) x[2:3] else c(NA, NA))
    if (ncol(result) == 0) return(list(gene_id = NA, gene_name = NA, gene_type = NA))
    # Create a named list
    row <- result[,1]
    names(row) <- c("key", "value")
    as.list(setNames(row["value"], row["key"]))
  }
  
  # Apply parsing (This is slow in R for huge files, consider using stringi or custom C++ in production)
  # For demo, we use a loop or vapply alternative.
  # Here we use a simpler approach: extract specific fields
  extract_field <- function(field_name) {
    sapply(gtf$attribute, function(x) {
      m <- regexpr(paste0(field_name, '[^"]*"([^"]+)"'), x)
      ifelse(m > 0, substr(x, m + nchar(field_name) + 2, m + attr(m, "match.length") - 3), NA)
    })
  }
  
  gtf$gene_id <- extract_field("gene_id")
  gtf$gene_name <- extract_field("gene_name")
  gtf$gene_type <- extract_field("gene_biotype") # Standard GTF uses gene_biotype
  if (is.null(gtf$gene_type)) gtf$gene_type <- extract_field("gene_type")
  
  # Handle missing gene_name (fallback logic)
  gtf$gene_name <- ifelse(is.na(gtf$gene_name), 
                           ifelse(!is.na(gtf$gene), gtf$gene, gtf$product), 
                           gtf$gene_name)
  
  # Handle missing gene_type
  gtf$gene_type <- ifelse(is.na(gtf$gene_type), gtf$gene_biotype, gtf$gene_type)
  
  # Extract version from gene_id (remove .1, .2 etc.)
  gtf$gene_id <- sub("\\..*", "", gtf$gene_id)
  
  # Calculate TSS (First)
  # '+' strand: TSS is start; '-' strand: TSS is end
  gtf$first <- ifelse(gtf$strand == "+", gtf$start, gtf$end)
  
  # Reorder columns to put 'first' after 'frame'
  cols_order <- c(
    "chr", "source", "feature", "start", "end", "score", "strand", "frame", "first",
    setdiff(colnames(gtf), c("chr", "source", "feature", "start", "end", "score", 
                             "strand", "frame", "first", "attribute")), "attribute"
  )
  gtf <- gtf[, ..cols_order]
  gtf$attribute <- NULL # Remove original attribute column
  
  # Apply Filters
  if (!is.null(chr)) gtf <- gtf[chr == chr]
  if (!is.null(strand)) gtf <- gtf[strand == strand]
  if (!is.null(gene_id)) gtf <- gtf[gene_id == gene_id]
  if (!is.null(gene_name)) gtf <- gtf[gene_name == gene_name]
  if (!is.null(gene_type)) gtf <- gtf[gene_type == gene_type]
  
  return(gtf)
}

#' Get Promoter Regions
#'
#' @param gene_info Result from get_gene_infor.
#' @param chrom_sizes Result from get_chrom_sizes.
#' @param mode Character. One of 'tss2tsv', 'tss2bed', 'promoter2tsv', 'promoter2bed', 'promoter2fa'.
#' @param up Numeric. Upstream region (default 2000).
#' @param down Numeric. Downstream region (default 1000).
#' @param genome_file Path to FASTA file (required if mode='promoter2fa').
#' @param output_file Character string. Path to save the output.
#' @return Writes file to disk. Returns NULL invisibly.
#' @export
get_promoter <- function(gene_info, chrom_sizes, mode, up = 2000, down = 1000, 
                         genome_file = NULL, output_file) {
  
  # Create a chromosome length lookup table
  chrom_lookup <- setNames(chrom_sizes$length, chrom_sizes$chr)
  
  # Helper function to get chromosome length safely
  get_chrom_length <- function(chr_name) {
    len <- chrom_lookup[chr_name]
    if (is.null(len) || is.na(len)) return(Inf) else return(len)
  }
  
  # Calculate Promoter regions based on strand
  calculate_coords <- function(row, strand, first, up, down, chrom_len) {
    if (strand == "+") {
      start_calc <- max(1, first - up)
      end_calc <- min(chrom_len, first + down)
    } else if (strand == "-") {
      start_calc <- max(1, first - down)
      end_calc <- min(chrom_len, first + up)
    } else {
      start_calc <- end_calc <- NA
    }
    return(c(start_calc, end_calc))
  }
  
  # Apply calculation
  coords <- mapply(calculate_coords, 
                   gene_info$strand, gene_info$first, 
                   MORE_ARGS = list(up = up, down = down, chrom_len = sapply(gene_info$chr, get_chrom_length)),
                   SIMPLIFY = TRUE)
  
  gene_info$promoter_start <- coords[1, ]
  gene_info$promoter_end <- coords[2, ]
  
  # Output based on mode
  switch(mode,
    "tss2tsv" = {
      # Just output TSS as a point
      gene_info$tss <- gene_info$first
      cols <- c("chr", "source", "feature", "start", "end", "score", "strand", "frame", "tss", "gene_id", "gene_name", "gene_type")
      fwrite(gene_info[, ..cols], file = output_file, sep = "\t", quote = FALSE, col.names = FALSE)
    },
    "tss2bed" = {
      gene_info$tss_start <- gene_info$first
      gene_info$tss_end <- gene_info$first
      cols <- c("chr", "tss_start", "tss_end", "gene_id", "score", "strand", "gene_name", "gene_type")
      fwrite(gene_info[, ..cols], file = output_file, sep = "\t", quote = FALSE, col.names = FALSE)
    },
    "promoter2tsv" = {
      cols <- c("chr", "source", "feature", "start", "end", "score", "strand", "frame", "promoter_start", "promoter_end", "gene_id", "gene_name", "gene_type")
      fwrite(gene_info[, ..cols], file = output_file, sep = "\t", quote = FALSE, col.names = FALSE)
    },
    "promoter2bed" = {
      cols <- c("chr", "promoter_start", "promoter_end", "gene_id", "score", "strand", "gene_name", "gene_type")
      fwrite(gene_info[, ..cols], file = output_file, sep = "\t", quote = FALSE, col.names = FALSE)
    },
    "promoter2fa" = {
      if (is.null(genome_file)) stop("genome_file parameter is required for mode 'promoter2fa'")
      
      # Create a GRanges object for the promoter regions
      gr <- makeGRangesFromDataFrame(
        gene_info,
        seqnames.field = "chr",
        start.field = "promoter_start",
        end.field = "promoter_end",
        strand.field = "strand",
        keep.extra.columns = TRUE
      )
      
      # Export to BED temporary file
      temp_bed <- tempfile(fileext = ".bed")
      export.bed(gr, temp_bed)
      
      # Use rtracklayer to fetch sequences
      # Note: This requires the BSgenome package or the fasta file to be indexed
      # We use the fasta file directly here
      sequences <- getSeq(
        DNAStringSet(genome_file),
        gr
      )
      
      # Write to FASTA
      writeXStringSet(sequences, output_file)
    },
    stop("Invalid mode selected.")
  )
  
  invisible(NULL)
}