# plot legend new line insert helper
insert_line_breaks <- function(text, width = 20, max_dist = 5) {
  # Ensure max_dist is not greater than width
  if (max_dist > width) {
    max_dist <- width
  }
  
  sapply(text, function(x) {
    # Check for \nn = and strip it off along with everything after it
    nn_pos <- regexpr("\\\nn =", x)
    if (!is.na(nn_pos) && nn_pos > 0) {
      x <- substr(x, 1, nn_pos - 1) %>% str_remove(.,"`")
    }
    
    # Add line breaks after all colons
    x <- str_remove_all(x, "\n")
    x <- gsub(":", ":\n", x)
    
    # Split text by existing line breaks to process each segment
    segments <- strsplit(x, "\n")[[1]]
    
    # Process each segment for additional line breaks if needed
    processed_segments <- sapply(segments, function(segment) {
      # Check if the segment length exceeds the specified width
      if (nchar(segment) > width) {
        
        # Find positions of underscores, spaces, or hyphens after the width position
        search_start <- max(1, width - max_dist)
        search_end <- min(nchar(segment), width + max_dist)
        search_text <- substr(segment, search_start, search_end)
        
        all_pos <- unlist(gregexpr("[_ -]", search_text)) + search_start - 1
        # Remove invalid positions
        all_pos <- all_pos[all_pos > 0 & all_pos <= nchar(segment)]
        
        # Check if any break points were found within acceptable range
        valid_pos <- all_pos[all_pos >= (width - max_dist) & all_pos <= (width + max_dist)]
        
        if(length(valid_pos) == 0) {
          # No break points found within acceptable range - force break at width
          pos <- width
        } else {
          # Use the break point closest to the target width
          pos <- valid_pos[which.min(abs(valid_pos - width))]
        }
        
        # Insert the line break
        if(pos < nchar(segment)) {  # Don't break if it's at the very end
          segment <- paste0(substr(segment, 1, pos), "\n", substr(segment, pos + 1, nchar(segment)))
        }
        
        # Recursively process the remaining part if it's still too long
        remaining <- substr(segment, pos + 2, nchar(segment))  # +2 to account for the \n
        if(!is.na(remaining) && nchar(remaining) > width) {
          # Recursively process the remaining text
          processed_remaining <- insert_line_breaks(remaining, width, max_dist)
          segment <- paste0(substr(segment, 1, pos + 1), processed_remaining)
        }
      }
      return(segment)
    })
    
    # Rejoin all segments with line breaks
    x <- paste(processed_segments, collapse = "\n")
    
    return(x)
  })
}

# basic test for valid rgb color and type and
# switches hex <--> rgb, able to apply tint colors
RgbToHex <- function(x, 
                     convert = "hex", 
                     tint = FALSE) {
  if(str_count(x, ",") == 2){
    # hex <- rgb
    myhex <- try(rgb(str_split_fixed(x,",",n=3),
                     maxColorValue = 255), silent = TRUE)
    if("try-error" %in% class(myhex)){
      myhex <- "#000000"
      mygrb <- "0,0,0"
    } else {
      myrgb <- x
    }
  } else {
    myrgb <- try(col2rgb(x), silent = TRUE)
    if("try-error" %in% class(myrgb)){
      myhex <- "#000000"
      myrgb <- "0,0,0"
    } else {
      myhex <- x
      myrgb <- paste(myrgb, collapse = ",")
    }
  }
  if (is.numeric(tint)) {
    myhex <- lighten(myhex,amount = 0.2 * (tint-1))
    myrgb <- col2rgb(myhex)
  } 
  if(convert == "hex"){
    return(myhex)
  } else {
    return(myrgb) 
  }
}

# finds first partial match to gene list input 
MatchGenes <- function(common_list, gene_list, bedfile = FALSE) {
  
  if (bedfile | all(c("chrom", "start", "end", "strand", "gene") %in% names(gene_list))) {
    # Pre-group once outside the pipe
    gl_grouped <- group_by(gene_list, strand)
    cl_grouped <- group_by(common_list, strand)
    
    tablefile <- bed_intersect(gl_grouped, cl_grouped, suffix = c("", ".y"),min_overlap = 1) %>%
      dplyr::filter(.overlap / pmin(end - start, end.y - start.y) >= 0.9) %>% 
      slice_max(.overlap, by = gene.y, n = 1, with_ties = FALSE) %>%
      slice_max(.overlap, by = gene,   n = 1, with_ties = FALSE) %>%
      select(-.overlap) %>%
      dplyr::rename(gene.x = gene.y) %>%
      select(!ends_with(".y")) %>%
      full_join(gene_list, by = c("chrom", "start", "end", "strand", "gene")) %>%
      dplyr::rename(org_gene = gene, gene = gene.x) %>%
      dplyr::relocate(gene, chrom, start, end, org_gene, strand, .before = last_col()) %>%
      distinct()
    
  } else {
    
    first_gene <- gene_list$gene[1]
    
    if (str_detect(first_gene, "\\|")) {
      gene_list <- separate(gene_list, gene, into = c("temp", "gene"),
                            sep = "\\|", extra = "drop")
      
      patterns  <- paste(gene_list$gene, collapse = "|")
      matched   <- common_list$gene[str_detect(common_list$gene, patterns)]
      
      tablefile <- map(gene_list$gene, \(g) str_subset(matched, g)) %>%
        setNames(gene_list$gene)
      
    } else if (str_detect(first_gene, "_")) {
      patterns  <- paste0(";", gene_list$gene, "\\|", collapse = "|")
      matched   <- common_list$gene[str_detect(common_list$gene, patterns)]
      tablefile <- map(gene_list$gene, \(g) str_subset(matched, paste0(";", g, "\\|"))) %>%
        setNames(gene_list$gene)
      
    } else {
      common_keys <- str_extract(common_list$gene, "[^;|]+$")
      idx         <- match(gene_list$gene, common_keys)          
      tablefile <- setNames(
        lapply(seq_along(gene_list$gene), \(i)
               if (!is.na(idx[i])) common_list$gene[idx[i]] else character(0)),
        gene_list$gene
      )
    }
    
    tablefile <- map_df(tablefile, as.data.frame, .id = "gene") %>%
      setNames(c("gene", ".x")) %>%
      distinct(gene, .keep_all = TRUE) %>%
      full_join(gene_list, by = "gene") %>%
      transmute(org_gene = gene, gene = .x) %>%
      dplyr::relocate(gene, org_gene, any_of("strand"), .before = last_col()) %>%
      distinct()
  }
  
  return(tablefile)
}

# sort out info on file/url
PrepMetaFile <- function(file_path, file_name) {
  # print("PrepMetaFile")
  # tests if loading a file with a list of address to remote files, requires .url.txt in file name
  if (str_detect(file_name, ".url.txt")) {
    col_names <- c("filepath", "group", "nick", "color")
    col_types <- cols(
      filepath = col_character(),
      group = col_character(),
      nick = col_character(),
      color = col_character()
    )
    meta_data <-
      suppressMessages(read_delim(
        file_path,
        delim = " ",
        col_names = col_names,
        col_types = col_types
      )) %>%
      mutate(nick = str_replace(nick, "\\.", "_")
      ) 
    
  } else {
    meta_data <-  tibble(
      filepath = file_path
    ) %>% 
      mutate(nick = str_split(file_name, "/", simplify = T) %>%
               as_tibble(., .name_repair = "unique") %>%
               pull(last_col()) %>%  
               str_remove(".matrix.gz") %>% 
               str_replace("\\.", "_")
      )
  }
  # update group column
  if(! "group" %in% names(meta_data)){
    meta_data <- meta_data %>% mutate(group = "self") 
  } else if(n_distinct(meta_data$group)==1 ){
    meta_data <- meta_data %>% mutate(group = "self") 
  } else {
    meta_data <- meta_data %>% group_by(group) %>% 
      mutate(group = paste(nick,collapse = ":")) %>% 
      ungroup()
  }
  # update color column  
  if(! "color" %in% names(meta_data)){
    meta_data <- meta_data %>% 
      mutate(color = sample(
        suppressWarnings(rep(brewer.pal(11, sample(
          kBrewerList, size = 1)),nrow(meta_data))) %>%
          grep("#FF", ., value = T, invert = T),
        size = nrow(meta_data))
      )
  } else {
    # converts color to hex 
    for(i in seq_along(meta_data$color))
      meta_data$color[i] <- RgbToHex(meta_data$color[i])
  }
  meta_data
}

# test file is there and what type
tableTestbin <- function(meta_data){
  # get info on file to help know what type it is
  # print("tableTestbin")
  rnaseq <- F
  # test if file can be loaded in and has a deeptools .matrix header
  read_test <-
    try(read_tsv(meta_data$filepath,n_max = 1,col_names = F, show_col_types = FALSE),silent = T)
  if ("try-error" %in% class(read_test) | !str_detect(read_test,"^@\\{")) {
    showModal(modalDialog(
      title = "Information message",
      paste(meta_data$nick, "can't find file or not .matrix file"),
      size = "s",
      easyClose = TRUE
    ))
    return()
  }
  num_bins <-
    count_fields(meta_data$filepath,
                 n_max = 1,
                 skip = 1,
                 tokenizer = tokenizer_tsv())
  col_names <- c("chrom", "start", "end","gene", "value", "strand", 1:(num_bins - 6))
  mylist <- c("bin size","upstream","downstream","body","unscaled 5 prime","unscaled 3 prime")
  
  meta <- read_tsv(meta_data$filepath,n_max = 1,col_names = F, show_col_types = FALSE)
  mm <- meta %>% str_remove_all("[@{}]|\\]|\\[") %>% str_split(",",simplify = T) %>% 
    str_replace_all(.,fixed('\"'),"") 
  type <- mm[str_which(mm,"ref point")] %>% str_replace_all(., "ref point:", "")
  
  if(type == "TSS"){
    type <- 5
  } else if(type == "TES") {
    type <- 3
  } else{
    type <- 543
  }
  # check if PI type
  if(num_bins == 8){
    type <- 2
  }
  
  header <- type
  for(i in mylist){
    header <- c(header,mm[str_which(mm,i)] %>% 
                  str_remove(.,i) %>% 
                  str_replace_all(., "[a-zA-Z: ]", ""))
  }
  binning <- header %>% as.numeric()
  # set labels every # bins
  if(num_bins < 106){
    if(type == 2 | as.double(binning[2]) < 6){
      everybp <- 1
    } else {
      if(as.double(binning[2]) > 10){
        everybp <- round(as.double(binning[2])*5, -2)
      } else {
        everybp <- round(as.double(binning[2])*5, -1)
      } 
    }
  } else {
    everybp <- round((num_bins-6)/10,-1)*binning[2]
  }
  binning <- c(binning,everybp)
  rnaseq <- mm[str_which(mm,"sample_labels:")] %>% str_detect(.,"_fw|_rev|_pos|_neg")
  
  list(num_bins = num_bins, col_names = col_names, binning = binning, rnaseq = rnaseq)
}

LoadTableFile <-
  function(meta_data,
           bin_colname) {
    # print("LoadTableFile")
    tablefile <- suppressMessages(
      read_tsv(
        meta_data$filepath,
        comment = "#",
        col_names = bin_colname$col_names,
        skip = 1,
        show_col_types = FALSE
      )
    ) %>%
      pivot_longer(cols = 7:(bin_colname$num_bins),
                   names_to = "bin",values_to = "score")
    
    tablefile %>%
      dplyr::mutate(bin = as.numeric(bin),
                    score = as.numeric(score),
                    set = meta_data$nick) %>%
      dplyr::mutate(score = na_if(score,Inf)) %>%
      replace_na(list(score = 0)) %>%
      distinct(gene, bin, .keep_all = T)
  }

# reads in gene list file(s), tests, fills out info and returns list_data
LoadGeneFile <-
  function(file_path,
           file_name,
           list_data,
           checkboxgenematch=F) {
    if ( str_detect(file_name,".matrix|.matrix.gz")){
      showModal(modalDialog(
        title = "Information message",
        paste(file_name, "can't load as a gene list at this time"),
        size = "s",
        easyClose = TRUE
      ))
      return()
    }
    legend_nickname <- last(str_split(file_name,"/",simplify = T)) %>% 
      str_remove(., ".tsv|.txt|.bed.gz|.bed") %>% str_replace("\\.","_")
    # checks if file with same nickname has already been loaded
    if (legend_nickname %in% names(list_data$gene_file)) {
      showModal(modalDialog(
        title = "Information message",
        paste(file_name, "has already been loaded"),
        size = "s",
        easyClose = TRUE
      ))
      legend_nickname <- paste0(legend_nickname, "_dup")
    }
    # gets number of columns in file, used to guess how to deal with file
    #  and checks if file exits
    num_col <-
      try(count_fields(file_path,
                       n_max = 1,
                       tokenizer = tokenizer_tsv()),silent = T)
    if ("try-error" %in% class(num_col) & num_col > 0) {
      showModal(modalDialog(
        title = "Information message",
        paste(file_name, "cant find file to load"),
        size = "s",
        easyClose = TRUE
      ))
      return()
    }
    if(str_detect(file_name, ".bed")){
      # reads in file
      bedfile <-
        suppressMessages(read_bed(file_path)) %>% 
        distinct(chrom,start,end,name,strand,.keep_all = T) %>% 
        group_by(chrom,name,strand) %>% summarise(start=min(start),end=max(end),.groups = "drop") 
      tablefile <- bedfile %>% 
        distinct(name,.keep_all = T) %>% mutate(gene=as.character(name))
      
      # checks gene list is a subset of what has been loaded
    } else {
      # reads in file
      tablefile <-
        suppressMessages(read_tsv(file_path,
                                  comment = "#",
                                  show_col_types = FALSE))
      # check and see if gene column has a name, if not assume first column 
      if(!"gene" %in% names(tablefile)){
        tablefile <-
          suppressMessages(read_tsv(file_path,
                                    comment = "#",
                                    col_names = FALSE,
                                    show_col_types = FALSE)) 
        names(tablefile)[1] <- "gene"
      }
      
      tablefile <- tablefile %>% 
        distinct(gene,.keep_all = T) %>% mutate(gene=as.character(gene))
      # checks gene list is a subset of what has been loaded
    }
    
    gene_names <- 
      semi_join(distinct(tablefile,gene), distinct(list_data$table_file,gene), by = "gene")
    # test data is compatible with already loaded data
    if (n_distinct(gene_names$gene, na.rm = T) < n_distinct(tablefile$gene)/2 | checkboxgenematch) {
      showModal(
        modalDialog(
          title = "Information message",
          " checking for non-exact gene name matchs
            This might take a few minutes",
          size = "s",
          easyClose = T
        )
      )
      if(str_detect(file_name, ".bed")){
        bedfilei <- bedfile %>% filter(!name %in% gene_names$gene) %>% dplyr::rename(gene=name)
        gene_names <- MatchGenes(distinct(list_data$table_file), bedfilei, bedfile = T) %>% 
          bind_rows(gene_names,.) %>% distinct()
        legend_nickname <- paste0(legend_nickname, "_intersected")
      } else {
        tablefile <- tablefile %>% filter(!gene %in% gene_names$gene) %>% filter(!gene %in% "gene")
        gene_names <- MatchGenes(distinct(list_data$table_file,chrom,start,end,gene,strand), distinct(tablefile,gene,.keep_all = T)) %>% 
          bind_rows(gene_names,.) %>% distinct()
      }
      # tries to grep lists and find matches
      
      if (n_distinct(gene_names$gene, na.rm = T) == 0) {
        showModal(
          modalDialog(
            title = "Information message",
            " No genes found after pattern matching search",
            size = "s",
            easyClose = TRUE
          )
        )
        return()
      } else {
        showModal(
          modalDialog(
            title = "Information message",
            paste("Found", n_distinct(gene_names$gene, na.rm = T), "genes after pattern matching search"),
            size = "s",
            easyClose = TRUE
          )
        )
      }
    }
    # adds full n count to nickname
    my_name <- legend_nickname
    # preps meta data
    meta_data <- list_data$meta_data %>% 
      dplyr::filter(gene_list == "Complete") %>% 
      dplyr::mutate(gene_list = my_name, 
                    count = paste("n =", n_distinct(gene_names$gene, na.rm = T)),
                    sub = " ", onoff = "0",
                    plot_legend = " ")
    # saves data in list of lists
    list_data$gene_file[[my_name]]$full <- gene_names %>% distinct()
    list_data$gene_file[[my_name]]$info <- tibble(loaded_info =
                                                    paste("Loaded gene list from file",
                                                          legend_nickname,
                                                          Sys.Date()),
                                                  save_name = gsub(" ", "_", str_squish(paste(legend_nickname,
                                                                                              Sys.Date(), sep ="_"))),
                                                  col_info = "loaded file"
    )
    list_data$meta_data <- bind_rows(list_data$meta_data, meta_data)
    
    return(list_data)
  }

# gets y axis label landmarks
LinesLableLandmarks <- function(myinfo){
  # print("LinesLableLandmarks")
  # type, bp/bin, before, after, body, un5, un3, spacing
  # myinfo <- c(543,100,1500,3500,2000,500,500,500)
  
  # grab type
  mytype <- myinfo[1]
  # convert to double
  myinfo <- suppressWarnings(as.double(myinfo))
  # TSS landmark
  if(mytype != 3) {
    tssbin <- myinfo[3]/myinfo[2]
  } else {
    tssbin = 0
  }
  # TES landmark
  if(mytype != 5){
    tesbin <- sum(myinfo[c(3,5:7)])/myinfo[2]
  } else {
    tesbin <- 0
  }
  # scaled body landmarks
  if (any(myinfo[5:7] > 0)) {
    body1bin <- tssbin + myinfo[6]/myinfo[2]
    body2bin <- body1bin + myinfo[5]/myinfo[2]
    if(body1bin == tssbin){
      body1bin <- 0
    }
    if(body2bin == tesbin){
      body2bin <- 0
    }
  } else {
    body1bin <- 0
    body2bin <- 0
  }
  
  floor(c(tssbin, tesbin, body1bin, body2bin, myinfo[8]/myinfo[2]))
}


# Sets plot lines and labels colors
# makes plot ascetics  
LinesLabelsPlot <-
  function(myinfo,
           body1color,
           body1line,
           body2color,
           body2line,
           tsscolor,
           tssline,
           tescolor,
           tesline,
           use_plot_breaks_labels,
           use_plot_breaks,
           vlinesize,
           linesize,
           fontsizex,
           fontsizey,
           legendsize, 
           legendbrake, 
           legendbrakespace,
           myalpha,
           lineloc) {
    # print("lines and labels plot fun")
    # myinfo <- c(543,100,1500,3500,2000,500,500,500)
    
    tssbin <- lineloc[1]
    tesbin <- lineloc[2]
    body1bin <- lineloc[3]
    body2bin <- lineloc[4]
    binspace <- lineloc[5]
    binsize <- myinfo[8]
    if (length(use_plot_breaks_labels) > 0) {
      mycolors <- rep("black", length(use_plot_breaks))
      use_virtical_line <- lineloc[1:4]
      if (!is.na(tssbin) & tssbin > 0) {
        mycolors[which(use_plot_breaks == tssbin)] <- tsscolor
        use_virtical_line[1] <- tssbin
        if (!is.na(body1bin) &
            !is.na(body2bin) &
            tssbin < body1bin &
            body1bin < body2bin &
            body2bin < tesbin & tesbin <= last(use_plot_breaks)) {
          use_virtical_line[3:4] <- c(body1bin, body2bin)
        }
      }
      if (!is.na(tesbin) & tesbin > 0) {
        mycolors[which(use_plot_breaks == tesbin)] <- tescolor
        use_virtical_line[2] <- tesbin
      }
    } else {
      use_plot_breaks <- 0
      use_plot_breaks_labels <- "none"
      use_virtical_line <- c(NA, NA, NA, NA)
    }
    # vertical line set up
    use_virtical_line_color <-
      c(tsscolor, tescolor, body1color, body2color)
    use_virtical_line_type <-
      c(tssline, tesline, body1line, body2line)
    use_plot_breaks <- na_if(use_plot_breaks, 0.5)
    use_virtical_line <- na_if(use_virtical_line, 0.5)
    use_plot_breaks_labels <-
      use_plot_breaks_labels[!is.na(use_plot_breaks)]
    use_plot_breaks <- use_plot_breaks[!is.na(use_plot_breaks)]
    use_virtical_line_type <-
      use_virtical_line_type[!is.na(use_virtical_line)]
    use_virtical_line_color <-
      use_virtical_line_color[!is.na(use_virtical_line)]
    use_virtical_line <-
      use_virtical_line[!is.na(use_virtical_line)]
    list(
      myline = virtical_line_data_frame <- data.frame(
        use_virtical_line,
        use_virtical_line_type,
        use_virtical_line_color,
        stringsAsFactors = FALSE
      ),
      mycolors = mycolors,
      mybrakes = use_plot_breaks,
      mylabels = use_plot_breaks_labels,
      mysize = c(vlinesize, linesize, fontsizex, fontsizey, legendsize, myalpha, legendbrake, legendbrakespace),
      myset = c(body1bin, body2bin, tssbin, tesbin, binsize, binspace)
    )
  }


# Sets lines and labels
LinesLabelsSet <- function(myinfo,
                           landmarks,
                           totbins = 105,
                           tssname = "TSS",
                           tesname = "pA",
                           slider = F) {
  # print("LinesLabelsSet")
  lineloc <- c(NA, NA, NA, NA)
  mytype <- myinfo[1]
  myinfo <- suppressWarnings(as.double(myinfo))
  if (myinfo[8] > 0) {
    if(totbins > 3){
      if(slider){
        myinfo[8] <- myinfo[2]
        landmarks[5] <- 1
      }
      if(myinfo[3] == 1){
        myinfo[3] <- 0
      }
      # y asis locations and labels for 1:before
      if(landmarks[1] > 0){
        mod <- 0.5
      } else {
        mod <- 1
        landmarks[1] <- landmarks[2]
      }
      before <- seq(-myinfo[3], 0, by = myinfo[8])
      beforebins <- seq(1,  by = landmarks[5], length.out = length(before))
      # landmark1 is 5' end
      if(mytype == 3){
        tssname <- tesname
        before <- abs(before)
      }
      # make sure landmark is included properly 
      myloc <- which(before == 0 | beforebins == landmarks[1])
      if(!is_empty(myloc)){
        myloc <- max(myloc)
      }
      if (any(before == 0) | any(beforebins == landmarks[1])) {
        beforebins[myloc] <- landmarks[1] + mod
        before[myloc] <- tssname
      } else {
        beforebins <- sort(c(beforebins, landmarks[1] + mod))
        before <- append(before, tssname)
      }
      if(mytype == 3){
        lineloc[2] <- landmarks[1] + mod
      } else {
        lineloc[1] <- landmarks[1] + mod
      }
      
      # test for unscaled5prime and unscaled3prime landmarks
      if(any(c(landmarks[3],landmarks[4]) > 0) | mytype == 543){
        # unscaled5prime
        if(landmarks[3] > 0){
          # tss to unscaled5prime
          unscaled5prime <- seq(myinfo[8], (landmarks[3] - landmarks[1]) * myinfo[2], by = myinfo[8])
          unscaled5primebin <- seq(landmarks[1]+landmarks[5], by = landmarks[5], length.out = length(unscaled5prime))
          if(landmarks[1] == 0 & myinfo[8] == 1){
            unscaled5prime <- unscaled5prime + 1
            unscaled5primebin <- unscaled5primebin + 1
          }
          # make sure body brake is included
          if (!any(unscaled5primebin == landmarks[3])) {
            unscaled5prime <- append(unscaled5prime, (landmarks[3] - landmarks[1]) * myinfo[2])
            unscaled5primebin <- c(unscaled5primebin, landmarks[3])
          }
          lineloc[3] <- landmarks[3]
          # slider body
          if(slider){
            unscaled5prime <- c(paste0("5'unscale_",unscaled5prime), 
                                paste0("scaled_",seq_along((landmarks[3]+1):(landmarks[4]))))
            unscaled5primebin <- c(unscaled5primebin, (landmarks[3]+1):(landmarks[4]))
          }
        } else {
          unscaled5prime <- NULL
          unscaled5primebin <- NULL
        }
        
        if(landmarks[4] > 0){
          # unscaled3prime to last landmark
          unscaled3prime <-  abs(seq((landmarks[4] - landmarks[2]) * myinfo[2], 0, by = myinfo[8]))
          if(landmarks[4] == 1){
            unscaled3prime <- unscaled3prime + myinfo[2]
          }
          unscaled3primebin <- seq(landmarks[4]+1, by = landmarks[5], length.out = length(unscaled3prime))
          lineloc[4] <- landmarks[4]+1
          # make sure TES is included
          myloc <- which(unscaled3prime == 0 | unscaled3primebin == landmarks[2]+1)
          if(!is_empty(myloc)){
            myloc <- max(myloc)
          }
          if (any(unscaled3prime == 0) | any(unscaled3primebin == landmarks[2]+1)) {
            unscaled3primebin[myloc] <- landmarks[2] + .5
            unscaled3prime[myloc] <- tesname
          } else {
            unscaled3primebin <- sort(c(unscaled3primebin, landmarks[2] + .5))
            unscaled3prime[which(unscaled3primebin == landmarks[2] + .5)] <- tesname
          }
          lineloc[2] <- landmarks[2] + .5
          if(slider){
            unscaled3prime[which(unscaled3prime != tesname)] <- 
              paste0("3'unscale_",unscaled3prime[which(unscaled3prime != tesname)])
          }
        } else {
          unscaled3prime <- NULL
          unscaled3primebin <- NULL
        }
        before <- c(before,unscaled5prime,unscaled3prime)
        beforebins <- c(beforebins,unscaled5primebin,unscaled3primebin)
        
        tt <- c(myinfo[8], abs(totbins - landmarks[2]) * myinfo[2])
        TESname <- seq(min(tt),max(tt), by = myinfo[8])
        TESloc <-
          seq(landmarks[2] + landmarks[5],
              by = landmarks[5],
              length.out = length(TESname))
        # make sure last location is included
        if (!any(TESloc == totbins)) {
          TESname <- append(TESname, abs(totbins - landmarks[2]) * myinfo[2])
          TESloc <- c(TESloc, totbins)
        }
        # make sure TES is included
        if (!any(before == tesname)){
          before <- c(before,tesname,TESname)
          beforebins <- c(beforebins,landmarks[2] + .5,TESloc)
        } else {
          before <- c(before,TESname)
          beforebins <- c(beforebins,TESloc)
        }
        lineloc[2] <- landmarks[2] + .5
        # just 5' or 3'
      } else if(myinfo[8] <= myinfo[4]){
        landmark  <- trunc(last(beforebins)) + landmarks[5] 
        TESname <- seq(myinfo[8], myinfo[4], by = myinfo[8])
        TESloc <-
          seq(landmark,
              by = landmarks[5],
              length.out = length(TESname))
        # make sure last location is included
        if (!any(TESloc == totbins)) {
          TESname <- append(TESname, myinfo[4])
          TESloc <- c(TESloc, totbins)
        }
        if(mytype == 3 & slider){
          # sliders remove + if connected  
          TESname <- paste0("+ ", TESname)
        }
        before <- c(before,TESname)
        beforebins <- c(beforebins,TESloc)
      } else {
        before <- c(before,NA)
        beforebins <- c(beforebins,totbins)
      }
      # put it all together
      use_plot_breaks <- beforebins
      use_plot_breaks_labels <- before
    } else{
      use_plot_breaks <- c(1,2)
      use_plot_breaks_labels <- c(1,2)
    }
  } else {
    # just print bin numbers
    use_plot_breaks <-
      seq(1,totbins,by=ceiling(totbins/10))
    use_plot_breaks_labels <- use_plot_breaks
  }
  if(slider){
    use_plot_breaks_labels <- make.unique(as.character(use_plot_breaks_labels), sep = "_")
  }
  use_plot_breaks_labels <- use_plot_breaks_labels[which(use_plot_breaks <= totbins)]
  use_plot_breaks <- use_plot_breaks[which(use_plot_breaks <= totbins)]
  lineloc <- c(lineloc, landmarks[5])
  list(mybrakes = use_plot_breaks,
       mylabels = use_plot_breaks_labels,
       lineloc = lineloc)
}

# takes info from file type and number of bins to pre set tools sliders
SlidersSetsInfo <- function(slider_breaks, type){
  # 5Min, 5Max, 3Min, 3Max
  # print("SlidersSetsInfo")
  num_bins <- max(slider_breaks$mybrakes)
  
  if (type == 2 | num_bins == 2) { 
    setsliders <- slider_breaks$mylabels[c(1,1,2,2)]
    
  } else if(type == 543) {
    setsliders <- c(slider_breaks$mylabels[c(floor(num_bins*.19),
                                             floor(num_bins*.24))],
                    NA,NA) 
    
  } else if (type == 5) {
    setsliders <- c(slider_breaks$mylabels[c(floor(num_bins*.25)+1,
                                             floor(num_bins*.75)+1)],
                    NA,NA)
    
  } else if (type == 3) {
    setsliders <- c(slider_breaks$mylabels[c(1,floor(num_bins/3.2),
                                             floor(num_bins/3.2)+1)],
                    NA,NA)
  } else {
    setsliders <- c(slider_breaks$mylabels[c(1,num_bins)],
                    NA,NA)
  }
  setsliders
}

# records check box on/off
CheckBoxOnOff <- function(check_box, list_data) {
  if(!all(is.na(names(check_box)))){
    list_data <- full_join(list_data,check_box,by=c("set","gene_list")) %>%
      dplyr::filter(!is.na(set)) %>% 
      dplyr::mutate(onoff=if_else(is.na(onoff.y),"0",set)) %>% 
      dplyr::select(-onoff.y,-onoff.x) %>%
      distinct()
  }
  list_data
}

# input data list, output filtered and bound data with plot legend column
Active_list_data <-
  function(list_data, group=F, fulljoin=F,legend_brake=20,legend_brake_size=5) {
    table_file <- list_data$table_file
    gene_file <- list_data$gene_file
    meta_data <- list_data$meta_data
    list_data_out <- NULL
    # print("active data function")
    for ( i in names(gene_file) ){
      # checks to see if at least one file in list is active
      if (meta_data %>% dplyr::filter(gene_list == i & onoff != 0) %>% nrow() == 0) {
        next()
      } else {
        if(group){
          meta_data <- meta_data %>% group_by(group,gene_list) %>% 
            mutate(onoff=if_else(gene_list == i & any(onoff != 0),set,onoff)) %>% 
            ungroup()
        }
        my_sel <- meta_data %>% dplyr::filter(gene_list == i & onoff != 0)
        tf <- table_file %>% 
          dplyr::filter(set %in% my_sel$onoff)
        list_data_out[[i]] <- tf %>% 
          semi_join(., gene_file[[i]]$full, by = "gene") %>% 
          {if (fulljoin) complete(.,distinct(.,set),bin,gene,fill = list(score=0)) else .} %>% 
          group_by(gene) %>% filter(n_distinct(set)==length(my_sel$set)) %>% 
          mutate(chrom=last(chrom[!is.na(chrom)]),
                 start=last(start[!is.na(start)]),
                 end=last(end[!is.na(end)]),
                 value=last(value[!is.na(value)]),
                 strand=last(strand[!is.na(strand)])) %>% 
          ungroup() %>% dplyr::mutate(., gene_list = i)
        # test for empty results?
        if(fulljoin){
          my_sel <- my_sel %>% dplyr::mutate(.,sub = paste(sub, "Inc0"))
        }
        # adds line brakes for legend spacing
        my_sel2 <- my_sel %>% 
          # insert line brakes
          dplyr::mutate(., set2 = as_tibble(insert_line_breaks(set,legend_brake,legend_brake_size))$value,
                        gene_list2 = as_tibble(insert_line_breaks(i,legend_brake,legend_brake_size))$value,
                        group2=as_tibble(insert_line_breaks(group,legend_brake,legend_brake_size))$value,
                        real_count=paste0("n = ", n_distinct(list_data_out[[i]]$gene, na.rm = T))) %>% # gets real gene count
          # paste it all together
          dplyr::mutate(.,
                        plot_legend = paste(
                          set2,
                          gene_list2,
                          real_count, 
                          sep = '\n'),
                        group=paste(
                          group2,
                          gene_list2,
                          real_count, 
                          sep = '\n')
          ) %>% dplyr::select(set,plot_legend,group)
        list_data_out[[i]] <- list_data_out[[i]] %>% inner_join(.,my_sel2,by="set")
      }
    }
    return(bind_rows(list_data_out))
  }

# apply math to data file and get ready to plot
ApplyMath <-
  function(list_data,
           use_math = "mean",
           relative_frequency = "none",
           normbin = 0,
           normmin = 0,
           group = FALSE,
           myabs = FALSE,
           binnorm = "divide") {
    # print("applymath fun")
    # normalize per gene relative frequency
    if(myabs){
      list_data <- list_data %>% 
        dplyr::mutate(score = abs(score))
    }
    if(is_empty(normbin)){
      normbin <- 0
    }
    if (relative_frequency == "rel gene frequency") {
      list_data <- list_data %>% group_by(plot_legend, gene) %>%
        dplyr::mutate(score = score / abs(sum(score, na.rm = TRUE))) %>%
        ungroup()
    }
    # apply mean/median/sum/var
    list_data <- list_data %>% group_by(set, plot_legend, bin, group, gene_list) %>%
      summarise(value = get(use_math)(score, na.rm = T), .groups="drop")
    # norm to bin or overall relative frequency
    if (normbin > 0) {
      if(binnorm == "divide"){
        list_data <- list_data %>% 
          group_by(plot_legend) %>%
          arrange(bin) %>%
          dplyr::mutate(value = value / abs(value[bin==normbin])) %>%
          ungroup()
      } else {
        list_data <- list_data %>% 
          group_by(plot_legend) %>%
          arrange(bin) %>%
          dplyr::mutate(value = value - value[bin==normbin]) %>%
          ungroup()
      }
    } else if (relative_frequency == "relative frequency") {
      list_data <- list_data %>%
        group_by(plot_legend) %>%
        dplyr::mutate(value = value / abs(sum(value))) %>%
        ungroup()
    }
    if(normmin == "min"){
      # re-scales to min value so plots with -values can plot nicer with +values
      # might want to change so min value is from sample picked by user
      list_data <- list_data %>% 
        mutate(value2=-value[which.min(abs(value))]) %>% 
        mutate(value=if_else(value>0,value+value2,value-value2)) %>% 
        select(-value2)
    }
    # finish making file ready for ggplot
    if(group){
      list_data <- select(list_data, -plot_legend) %>% 
        # collapse plot_legend down to 1 per group
        right_join(.,distinct(list_data,group,gene_list,.keep_all = T) %>% 
                     select(group, plot_legend, gene_list),by=c("group","gene_list")) %>% 
        # update set for plot color and plot_legend group name
        transmute(set = plot_legend,plot_legend=group,bin=bin,value=value) %>% 
        group_by(set, bin,plot_legend) %>% 
        # mean groups and set min and max for geom_ribbon
        summarise(min=min(value),max=max(value),
                  value = mean(value), .groups = "drop") 
    } else {
      # set min and max for geom_ribbon place holders
      list_data <- list_data %>% 
        mutate(set=plot_legend,min=value,max=value)
    }
    return(list_data)
  }

# YaxisValuetTest gathers values
YaxisValuetTest <- function(ttest, hlinettest, selectttestlog ){
  mm <- round(extendrange(range(ttest$p.value, na.rm = T,finite=T),f = .1),digits = 2)
  p_cutoff <- hlinettest
  if(selectttestlog == "-log"){
    p_cutoff <- -log(hlinettest)
  } else if(selectttestlog == "-log10"){
    p_cutoff <- -log10(hlinettest)
  }
  if(mm[1] > 0){
    mm[1] <- 0
  }
  if(mm[2] < p_cutoff){
    mm[2] <- p_cutoff
  }
  mm <- c(round(min(mm), 4),round(max(mm), 4))
  return(mm)
}

# applys t.test to active data
ApplyTtest <-
  function(list_data,
           switchttest,
           use_tmath,
           switchttesttype,
           padjust,
           my_alt, 
           my_exact, 
           my_paired,
           group = FALSE,
           legend_brake=20,
           legend_brake_size=5
  ) {
    # t.test comparing files in same gene list
    ttest <- NULL
    if(switchttest != "none"){
      if(group){
        list_data <- list_data %>% 
          dplyr::mutate(set= gsub("\n", "", group)) 
      }
      if(switchttest == "by lists" & n_distinct(list_data$gene_list, na.rm = T) > 1){
        list_data <- list_data %>% 
          rename(set=gene_list,gene_list=set)
      }
      n_test <- list_data %>% group_by(gene_list) %>% 
        summarise(n=n_distinct(set), .groups= "drop")
      
      for(i in n_test$gene_list){
        if(n_test %>% dplyr::filter(gene_list == i) %>% dplyr::select(n) > 1){
          ttest[[i]] <- bind_rows(try_t_test(list_data %>% dplyr::filter(gene_list == i), i,
                                             use_tmath,switchttesttype,padjust,
                                             my_alt, noquote(my_exact), noquote(my_paired),
                                             legend_brake=20,legend_brake_size=5)) %>% 
            dplyr::mutate(myline = 1,
                          mycol = "#000000" )
        } 
      }
    } 
    bind_rows(ttest)
  }

# makes sure t test wont crash on an error
try_t_test <- function(db,my_set,my_math ="none",my_test="t.test",padjust="fdr",
                       alternative="two.sided", exact=FALSE, paired=FALSE,
                       legend_brake=20,legend_brake_size=5){
  # print("try t.test")
  exact <- if_else(exact=="TRUE",TRUE,FALSE)
  paired <- if_else(paired=="TRUE",TRUE,FALSE)
  combn(unique(db$set),2) -> my_comparisons
  my_comparisons2 <- list()
  db_out <- list()
  for(cc in 1:ncol(my_comparisons)){
    my_comparisons2[[cc]] <- (c(my_comparisons[1,cc],my_comparisons[2,cc]))
  }
  db <- spread(db,set,score) 
  for(i in my_comparisons2){
    db2 <- dplyr::select(db, gene,bin,all_of(i)) %>% 
      rename(score.x=all_of(names(.)[3]), score.y=all_of(names(.)[4])) 
    
    myTtest <- tibble(bin=NA,p.value=NA)
    
    for(t in unique(db2$bin)){
      x.score <- dplyr::filter(db2, bin ==t)
      y.score <- dplyr::filter(db2, bin ==t)
      kk <- try(get(my_test)(x.score$score.x,y.score$score.y,
                             alternative = alternative, 
                             exact=exact, 
                             paired=paired)$p.value)
      if("try-error" %in% class(kk) | !is.numeric(kk)){
        kk <-1
      }
      myTtest <- myTtest %>% add_row(bin = t, p.value=kk)
    }
    myTtest <- myTtest %>% dplyr::filter(!is.na(bin))
    if(padjust != "NO"){
      myTtest <- myTtest %>% dplyr::mutate(p.value=p.adjust(p.value,method = padjust))
    }
    if(my_math =="-log"){
      myTtest <- myTtest %>% dplyr::mutate(p.value=if_else(p.value==0,2.2e-16,p.value)) %>% dplyr::mutate(p.value=-log(p.value))
    } else if(my_math =="-log10"){
      myTtest <- myTtest %>% dplyr::mutate(p.value=if_else(p.value==0,2.2e-16,p.value)) %>% dplyr::mutate(p.value=-log10(p.value))
    }
    db_out[[str_c(i,collapse = "-")]] <- myTtest %>% 
      dplyr::mutate(., set = paste(
        paste0(as_tibble(insert_line_breaks(str_split_fixed(str_c(i,collapse = "-"), "\n",n=2)[,1],legend_brake,legend_brake_size))$value,
               as_tibble(insert_line_breaks(str_split_fixed(str_c(i,collapse = "-"), "\n",n=2)[,2],legend_brake,legend_brake_size))$value),
        as_tibble(insert_line_breaks(str_split_fixed(my_set, "\n", n=2)[,1],legend_brake,legend_brake_size))$value,
        str_split_fixed(my_set, "\n", n=2)[,2],
        sep = '\n'
      ))
    
  }
  
  db_out
}

# overall p.value for the bins that are plotted (within xBinRange)
# collapses each gene to its mean score across the plotted bins, then runs one
# test per comparison with the same test settings used for the per-bin t.test.
# returns the raw (not -log) p.value; NULL if nothing can be tested
ApplyOverallTtest <-
  function(list_data,
           switchttest,
           xBinRange,
           switchttesttype,
           padjust,
           my_alt,
           my_exact,
           my_paired,
           group = FALSE) {
    if(switchttest == "none" | is_empty(list_data)){
      return(NULL)
    }
    # summarise() sorts the rows, but the comparison order (and so the legend label)
    # follows the order sets first appear in the data. Keep the original row order
    # so the labels match the per-bin t.test.
    list_data <- list_data %>%
      dplyr::mutate(row_order = dplyr::row_number()) %>%
      dplyr::filter(between(as.numeric(bin), xBinRange[1], xBinRange[2])) %>%
      dplyr::group_by(across(-c(bin, score, row_order))) %>%
      dplyr::summarise(score = mean(score, na.rm = TRUE),
                       row_order = min(row_order), .groups = "drop") %>%
      dplyr::arrange(row_order) %>%
      dplyr::select(-row_order) %>%
      dplyr::mutate(bin = 1)
    if(nrow(list_data) == 0){
      return(NULL)
    }
    # a single "bin" is left, so use_tmath = "none" keeps the raw p.value
    out <- ApplyTtest(list_data, switchttest, "none", switchttesttype, padjust,
                      my_alt, my_exact, my_paired, group)
    if(is_empty(out)){
      return(NULL)
    }
    dplyr::select(out, set, p.value)
  }

# gather relevant plot option data
MakePlotOptionttest <- function(list_data, Y_Axis_TT,my_ttest_log,hlineTT,pajust,ttype) {
  if(is_empty(list_data)){
    return(NULL)
  }
  # print("plot options ttest fun")
  out_options <- list_data %>% select(-bin, -p.value) %>% distinct(set,myline,mycol)
  list_data_frame <- NULL
  
  ldf <- duplicated(out_options$mycol)
  for (i in seq_along(out_options$mycol)) {
    if (ldf[i]) {
      out_options$mycol[i] <-
        RgbToHex(out_options$mycol[i], convert = "hex", tint = i)
    }
  }
  
  list_data_frame$options_main_tt <- out_options
  list_data_frame$ylimTT <- Y_Axis_TT
  if(pajust != "none"){
    pp <- paste0("p.adjust:", pajust)
  } else{
    pp <- "p.value"
  }
  if(my_ttest_log == "-log"){
    list_data_frame$hlineTT <- -log(hlineTT)
    list_data_frame$ylabTT <- paste0(my_ttest_log,"(",pp,")"," ",ttype)
  } else if(my_ttest_log == "-log10"){
    list_data_frame$hlineTT <- -log10(hlineTT)
    list_data_frame$ylabTT <- paste0(my_ttest_log,"(",pp,")"," ",ttype)
  } else{
    list_data_frame$hlineTT <- hlineTT
    list_data_frame$ylabTT <- paste0(pp," ",ttype)
  }
  
  return(list_data_frame)
}

# gather relevant plot options from meta_data, outputs for ggplot
MakePlotOptionFrame <- function(meta_data) {
  # print("plot options fun")
  # checks to see if at least one file in list is active
  if (meta_data %>% dplyr::filter(onoff != 0) %>% nrow() == 0) {
    return(NULL)
  } else {
    meta_data <- meta_data %>%
      dplyr::mutate(
        myline = 1,
        set=plot_legend
      )
  }
  # tint if same color is used more then once
  md <- meta_data %>% filter(onoff != 0)
  for(s in distinct(md, onoff)$onoff) {
    # ensure each set has a unique color
    if (sum(md$onoff == s) > 1) {
      # if more than 1, use tint to differentiate
      ldf <-  duplicated(md$mycol[md$onoff == s])
      for (i in seq_along(ldf)) {
        if (ldf[i]) {
          md$mycol[md$onoff == s][i] <- RgbToHex(md$mycol[md$onoff == s][i], convert = "hex", tint = i)
          meta_data <- mutate(meta_data,mycol=if_else(meta_data$plot_legend == md$plot_legend[md$onoff == s][i], md$mycol[md$onoff == s][i], mycol))
        }
      }
    }
  }
  
  
  
  return(meta_data)
} 

# main ggplot function
GGplotLineDot <-
  function(list_long_data_frame,
           xBinRange,
           plot_options,
           yBinRange,
           line_list,
           use_smooth,
           smooth_span,
           plot_ttest,
           use_log2,
           use_y_label,
           plot_occupancy,
           auc = FALSE) {
    plot_options <- list_long_data_frame %>% 
      distinct(set,plot_legend) %>% right_join(plot_options,.,by="set") %>% 
      dplyr::rename(plot_legend=plot_legend.y) %>% dplyr::select(-plot_legend.x) %>% 
      dplyr::mutate(set = plot_legend) %>% distinct(.,set,.keep_all = T)
    list_long_data_frame <- list_long_data_frame %>% 
      dplyr::mutate(set = plot_legend)
    list_long_data_frame$set <- factor(list_long_data_frame$set, levels = plot_options$set)
    
    legend_space <- lengths(strsplit(sort(plot_options$set), "\n")) / 1.1
    if (use_log2) {
      gp <-
        ggplot(
          list_long_data_frame,
          aes(
            x = as.numeric(bin),
            y = log2(value),
            color = set,
            linetype = set
          )
        )
    } else {
      gp <-
        ggplot(
          list_long_data_frame,
          aes(
            x = as.numeric(bin),
            y = value,
            color = set,
            linetype = set
          )
        )
    }
    gp <- gp +
      geom_vline(                          
        data = line_list$myline,
        aes(xintercept = use_virtical_line),
        linewidth = line_list$mysize[1],
        linetype = line_list$myline$use_virtical_line_type,
        color = line_list$myline$use_virtical_line_color
      )
    
    if (use_smooth) {
      gp <- gp +
        geom_smooth(se = FALSE,
                    linewidth = line_list$mysize[2],
                    span = smooth_span, alpha=line_list$mysize[6]) 
    } else{
      gp <- gp +
        geom_line(linewidth = line_list$mysize[2],alpha=line_list$mysize[6])
    }
    gp <- gp + 
      geom_ribbon(aes(ymin=min,ymax=max,fill=set),linetype=0,alpha = 0.5) +
      scale_color_manual(values = setNames(plot_options$mycol, plot_options$set)) +
      scale_fill_manual(values = setNames(plot_options$mycol, plot_options$set)) +
      scale_linetype_manual(values = setNames(plot_options$myline, plot_options$set)) +
      ylab(use_y_label) +
      theme_bw() +
      theme(axis.title.x=element_blank(),
            axis.text.x=element_blank(),
            axis.ticks.x=element_blank())+
      theme(panel.grid.minor = element_blank(),
            panel.grid.major = element_blank()) +
      theme(axis.title.y = element_text(size =  line_list$mysize[4] + 4, margin = margin(2, 10, 2, 2))) +
      theme(axis.text.y = element_text(size = line_list$mysize[4],
                                       face = 'bold'))
    if(auc){
      plot_options <- list_long_data_frame %>% 
        group_by(set) %>% 
        summarise(AUC=paste("AUC =",round(AUC(value),2))) %>% 
        inner_join(.,plot_options,by="set") 
      gp <- gp + 
        annotate("text",
                 x=floor(seq(xBinRange[1],xBinRange[2],length=nrow(plot_options))),
                 y= Inf,vjust = 1.5, hjust = "inward",
                 color = plot_options$mycol,
                 label = plot_options$AUC)
      
    }
    if(!is_empty(LIST_DATA$ttest)){
      use_col_tt <- plot_ttest$options_main_tt$mycol
      use_line_tt <- plot_ttest$options_main_tt$myline
      names(use_col_tt) <- plot_ttest$options_main_tt$set
      names(use_line_tt) <- plot_ttest$options_main_tt$set
      # legend labels: append the overall p.value of the plotted bins to each entry
      tt_labels <- setNames(names(use_col_tt), names(use_col_tt))
      if(!is_empty(plot_ttest$overall)){
        overall_p <- setNames(plot_ttest$overall$p.value, plot_ttest$overall$set)
        has_p <- names(tt_labels) %in% names(overall_p)
        # try_t_test labels can end in a newline, drop it so there is no blank line
        tt_labels[has_p] <- paste0(
          sub("\\s+$", "", names(tt_labels)[has_p]), "\noverall p = ",
          ifelse(overall_p[names(tt_labels)[has_p]] < 0.001,
                 formatC(overall_p[names(tt_labels)[has_p]], format = "e", digits = 2),
                 formatC(overall_p[names(tt_labels)[has_p]], format = "f", digits = 3)))
      }
      legend_space_tt <- lengths(strsplit(tt_labels, "\n")) / 1.1
      gp2 <- ggplot(LIST_DATA$ttest, aes(y=p.value,x=bin,
                                         color=set,
                                         linetype = set)) + 
        geom_vline(
          data = line_list$myline,
          aes(xintercept = use_virtical_line),
          linewidth = line_list$mysize[1],
          linetype = line_list$myline$use_virtical_line_type,
          color = line_list$myline$use_virtical_line_color
        ) +
        geom_line(linewidth = line_list$mysize[2],alpha=line_list$mysize[6]) +
        scale_color_manual(values = use_col_tt, labels = tt_labels) +
        scale_linetype_manual(values = use_line_tt, labels = tt_labels)+
        geom_hline(yintercept = plot_ttest$hlineTT,color="blue") + 
        theme_bw() +
        xlab(paste(paste0(Sys.Date(),"\n"), paste(unique(
          plot_options$sub
        ), collapse = ",\n"), collapse = ", ")) +
        ylab(plot_ttest$ylabTT)+
        scale_x_continuous(breaks = line_list$mybrakes[between(line_list$mybrakes, xBinRange[1], xBinRange[2])],
                           labels = line_list$mylabels[between(line_list$mybrakes, xBinRange[1], xBinRange[2])]) +
        theme(axis.title.y = element_text(size =  line_list$mysize[4], margin = margin(2, 10, 2, 2))) +
        theme(axis.text.y = element_text(size = line_list$mysize[4],
                                         face = 'bold'))+
        theme(
          axis.text.x = ggtext::element_markdown(
            color = line_list$mycolors[between(line_list$mybrakes, xBinRange[1], xBinRange[2])],
            size = line_list$mysize[3],
            angle = -45,
            hjust = .1,
            vjust = .9,
            face = 'bold'
          )
        ) +
        theme(
          legend.title = element_blank(),
          legend.key = element_rect(linewidth = line_list$mysize[5] / 2, color = 'white'),
          legend.key.height = unit(legend_space_tt/1.2, "line"),
          legend.text = element_text(size = line_list$mysize[5]/1.2, face = 'bold')
        ) +
        coord_cartesian(xlim = xBinRange, ylim = plot_ttest$ylimTT)
      my_occupancy <- c(6 - plot_occupancy, plot_occupancy + .5)
      gp <- gp + coord_cartesian(xlim = xBinRange, ylim = unlist(yBinRange))
      suppressMessages(print(gp + gp2 + plot_layout(ncol = 1, heights = my_occupancy)))
      return(suppressMessages(gp+ gp2 + plot_layout(ncol = 1, heights = my_occupancy)))
    } else{
      gp <- gp + 
        xlab(paste(paste0(Sys.Date(),"\n"), paste(unique(
          plot_options$sub
        ), collapse = ", "), collapse = ", ")) +
        scale_x_continuous(breaks = line_list$mybrakes[between(line_list$mybrakes, xBinRange[1], xBinRange[2])],
                           labels = line_list$mylabels[between(line_list$mybrakes, xBinRange[1], xBinRange[2])]) +
        theme(axis.title.x = element_text(size =  line_list$mysize[3], vjust = .5)) +
        theme(
          axis.text.x = ggtext::element_markdown(
            color = line_list$mycolors[between(line_list$mybrakes, xBinRange[1], xBinRange[2])],
            size = line_list$mysize[3],
            angle = -45,
            hjust = .1,
            vjust = .9,
            face = 'bold'
          )
        ) +
        theme(
          legend.title = element_blank(),
          legend.key = element_rect(linewidth = line_list$mysize[5] / 2, color = 'white'),
          legend.key.height = unit(legend_space, "line"),
          legend.text = element_text(size = line_list$mysize[5], face = 'bold')
        )  +
        coord_cartesian(xlim = xBinRange, ylim = unlist(yBinRange))
      
      suppressMessages(print(gp))
      return(suppressMessages(gp))
    }
  }

# violin plot function
GGplotBoxViolin <-
  function(list_long_data_frame,
           xBinRange,
           plot_options,
           yBinRange,
           line_list,
           LLset,
           use_log2,
           use_y_label,
           bin_step = 1,  # Aggregate bins to reduce clutter
           plot_type = "boxplot") {  # "violin", "boxplot", or "both"
    
    # Setup plot options and data
    plot_options <- list_long_data_frame %>%
      distinct(set, plot_legend) %>% 
      right_join(plot_options, ., by = "set") %>% 
      dplyr::rename(plot_legend = plot_legend.y) %>% 
      dplyr::select(-plot_legend.x) %>% 
      dplyr::mutate(set = plot_legend) %>% 
      distinct(., set, .keep_all = TRUE)
    
    # Function to expand colors based on label matching
    expand_colors <- function(old_labels, old_colors, new_labels) {
      # Create a named vector of colors based on old labels
      color_map <- setNames(old_colors, old_labels)
      
      # Map new labels to colors, defaulting to black for unmatched labels
      new_colors <- sapply(new_labels, function(label) {
        if (label %in% names(color_map)) {
          color_map[label]
        } else {
          "black"
        }
      })
      
      return(unname(new_colors))
    }
    
    # Aggregate bins if needed
    list_long_data_frame <- list_long_data_frame %>%
      mutate(bin_group = floor((as.numeric(bin) - 1) / bin_step) * bin_step)
    
    if(bin_step > 1){ 
      # Apply to your line_list
      line_list$mycolors <- expand_colors(
        old_labels = line_list$mylabels,
        old_colors = line_list$mycolors,
        new_labels = LLset$mylabels
      )
      
      
      # Get original breaks and labels
      original_breaks <- LLset$mybrakes
      original_colors <- line_list$mycolors
      
      # Identify special positions
      tss_idx <- which(original_breaks == line_list$myline$use_virtical_line[1])
      pa_idx <- which(original_breaks == line_list$myline$use_virtical_line[2])
      
      # Create aggregated bins
      n_bins <- length(original_breaks[-c(tss_idx,pa_idx)])
      bin_starts <- seq(1, n_bins, by = bin_step)
      bin_ends <- c(bin_starts[-1] - 1, n_bins)
      
      original_labels <- LLset$mylabels[-c(tss_idx,pa_idx)]
      
      
      # Create new breaks and labels
      new_breaks <- c()
      new_labels <- c()
      new_colors <- c()
      
      for (i in 1:length(bin_starts)) {
        start_idx <- bin_starts[i]
        end_idx <- bin_ends[i]
        
        # Get color
        bin_color <- "black"
        
        # Get start and end labels
        start_label <- original_labels[start_idx]
        end_label <- original_labels[end_idx]
        
        # Check if TSS or pA falls in this range
        special_markers <- c()
        if (!is.na(tss_idx) && length(tss_idx) > 0 && between(tss_idx, start_idx, end_idx)) {
          special_markers <- c(special_markers, LLset$mylabels[tss_idx])
          bin_color <- c(bin_color,original_colors[tss_idx]) %>% unique()
        }
        if (!is.na(pa_idx) && length(pa_idx) > 0 && between(pa_idx, start_idx, end_idx)) {
          special_markers <- c(special_markers, LLset$mylabels[pa_idx])
          bin_color <- c(bin_color, original_colors[pa_idx]) %>% unique()
        }
        
        if(length(bin_color)>1){
          bin_color <- bin_color[!str_detect(bin_color,"black")]
          if(length(bin_color)>1){
            bin_color <- "purple"
          }
        }
        
        # Create label
        if (start_idx == end_idx) {
          # Single bin
          label <- start_label
        } else {
          # Range label
          label <- paste0(start_label, ":", end_label)
        }
        
        # Add special markers if present
        if (length(special_markers) > 0) {
          label <- paste0(label, " (", paste(special_markers, collapse = ","), ")")
        }
        
        new_labels <- c(new_labels, label)
        new_colors <- c(new_colors, bin_color)
      }
      
      # Update your line_list
      line_list$mybrakes <- unique(sort(list_long_data_frame$bin_group))
      line_list$mylabels <- new_labels
      line_list$mycolors <- new_colors
      
    } else {
      line_list$mybrakes <- line_list$mybrakes - 1
    }
    
    list_long_data_frame$set <- factor(list_long_data_frame$set, levels = plot_options$set)
    
    # Apply log2 transformation if requested
    if (use_log2) {
      list_long_data_frame <- list_long_data_frame %>%
        mutate(plot_value = log2(score + 1))  # Add pseudocount
      y_label <- use_y_label
    } else {
      list_long_data_frame <- list_long_data_frame %>%
        mutate(plot_value = score)
      y_label <- use_y_label
    }
    
    legend_space <- lengths(strsplit(sort(plot_options$set), "\n")) / 1.1
    
    # Create base plot
    gp <- ggplot(list_long_data_frame, 
                 aes(x = as.factor(bin_group), 
                     y = plot_value, 
                     fill = set))
    
    # Add plot type based on selection
    if (plot_type == "violin") {
      gp <- gp + 
        geom_violin(trim = TRUE, scale = "width", alpha = 0.7) +
        stat_summary(fun = mean, geom = "point", 
                     aes(group = set),
                     position = position_dodge(0.9),
                     size = 0.5, color = "black")
    } else if (plot_type == "boxplot") {
      gp <- gp + 
        geom_boxplot(alpha = 0.7, outlier.size = 0.5, outlier.alpha = 0.3)
    } else if (plot_type == "both") {
      gp <- gp + 
        geom_violin(trim = TRUE, scale = "width", alpha = 0.5) +
        geom_boxplot(width = 0.2, alpha = 0.7, outlier.size = 0.5)
    }
    
    # Add styling
    gp <- gp +
      scale_fill_manual(values = plot_options$mycol) +
      ylab(y_label) +
      theme_bw() +
      theme(axis.title.x = element_blank(),
            axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
            axis.ticks.x = element_line()) +
      theme(panel.grid.minor = element_blank(),
            panel.grid.major.x = element_blank()) +
      theme(axis.title.y = element_text(size = line_list$mysize[4] + 4, 
                                        margin = margin(2, 10, 2, 2))) +
      theme(axis.text.y = element_text(size = line_list$mysize[4],
                                       face = 'bold')) +
      theme(legend.title = element_blank(),
            legend.key = element_rect(linewidth = line_list$mysize[5] / 2, 
                                      color = 'white'),
            legend.key.height = unit(legend_space, "line"),
            legend.text = element_text(size = line_list$mysize[5], face = 'bold'))
    
    # Add vertical lines for regions (TSS, etc.)
    vline_positions <- line_list$myline$use_virtical_line
    vline_bins <- unique(floor(vline_positions / bin_step) * bin_step)
    
    for (i in seq_along(vline_bins)) {
      gp <- gp + 
        geom_vline(xintercept = match(vline_bins[i], 
                                      unique(sort(list_long_data_frame$bin_group))),
                   linewidth = line_list$mysize[1],
                   linetype = line_list$myline$use_virtical_line_type[i],
                   color = line_list$myline$use_virtical_line_color[i])
    }
    
    # Use in scale_x_discrete
    gp <- gp + 
      scale_x_discrete(
        breaks = floor(line_list$mybrakes),
        labels = line_list$mylabels
      ) + 
      theme(
        axis.text.x = ggtext::element_markdown(
          color = line_list$mycolors,  
          size = line_list$mysize[3],
          angle = -45,
          hjust = .1,
          vjust = .9,
          face = 'bold'
        )
      )
    
    # Add comparison statistics if using ggpubr
    if (length(unique(list_long_data_frame$set)) == 2) {
      # Only add comparisons if there are exactly 2 groups
      gp <- gp + 
        ggpubr::stat_compare_means(
          aes(group = set),
          method = "wilcox.test",
          label = "p.signif",
          hide.ns = TRUE,
          size = 3
        )
    }
    
    # mean line and dot
    gp <- gp + 
      stat_summary(fun = mean, geom = "line", 
                   aes(group = set, color = set),
                   linewidth = line_list$mysize[2],alpha=line_list$mysize[6],
                   position = position_dodge(0.9)) +
      stat_summary(fun = mean, geom = "point", 
                   aes(group = set, fill = set),
                   position = position_dodge(0.9),
                   size = line_list$mysize[2],
                   shape = 21,  # Filled circle with outline
                   color = "black",  # Black outline
                   stroke = line_list$mysize[6]) +  # Outline thickness
      scale_color_manual(values = plot_options$mycol, guide = "none")
    
    # Add x-axis labels
    gp <- gp + 
      xlab(paste(paste0(Sys.Date(), "\n"), 
                 paste(unique(plot_options$sub), collapse = ", "), 
                 collapse = ", ")) +
      coord_cartesian(ylim = unlist(yBinRange))
    
    suppressMessages(print(gp))
    return(suppressMessages(gp))
  }

# get min and max from apply math data set
YAxisValues <-
  function(apply_math,
           xBinRange,
           log_2 = F,
           yBinRange = c(0, 100)) {
    tt <- group_by(apply_math, set) %>%
      dplyr::filter(bin %in% xBinRange[1]:xBinRange[2]) %>%
      ungroup() %>%
      summarise(min(min, na.rm = T), max(max, na.rm = T),.groups="drop") %>%
      unlist(., use.names = FALSE)
    tt <-
      c(tt[1] + (tt[1] * (yBinRange[1] / 100)), tt[2] + (tt[2] * ((yBinRange[2] -
                                                                     100) / 100)))
    if (log_2) {
      tt <- log2((abs(tt))^(sign(tt)))
    }
    tt <- c(round(min(tt), 4),round(max(tt), 4))
    tt
  }

# Sets y label fix
YAxisLabel <-
  function(use_math = "mean",
           relative_frequency = "none",
           norm_bin = "NA",
           smoothed = F,
           log_2 = F,
           ViolinPlot = F) {
    if(ViolinPlot){
      use_y_label <- "bin counts"
      if(relative_frequency > 1){
        use_y_label <- paste0("Aggregate(",use_y_label,")")
      }
      if (log_2) {
        use_y_label <- paste0("log2(", use_y_label, ")")
      }
      return(use_y_label)
    }
    use_y_label <- paste(use_math, "of bin counts")
    if (relative_frequency == "rel gene frequency") {
      use_y_label <- paste("RF per gene :", use_y_label)
    } else if (relative_frequency == "relative frequency") {
      use_y_label <- paste(strsplit(use_y_label, split = " ")[[1]][1],
                           "bins : RF")
    }
    if (norm_bin != "NA") {
      if (relative_frequency == "rel gene frequency") {
        use_y_label <- paste(use_y_label, " : Norm ", norm_bin)
      } else {
        use_y_label <- paste(strsplit(use_y_label, split = " ")[[1]][1],
                             "bins : Normalize to ",
                             norm_bin)
      }
    }
    if (log_2) {
      use_y_label <- paste0("log2(", use_y_label, ")")
    }
    if (smoothed) {
      use_y_label <- paste0("smoothed(", use_y_label, ")")
    }
    use_y_label
  }

# filters based on gene size and separation
FilterSepSize <-
  function(genelist,
           separation = 0,
           minsize = 0,
           maxsize = 0,
           stranded = F){
    if(sum(separation,minsize,maxsize) == 0){
      return(tibble(gene=list()))
    }
    outlist <- genelist %>% 
      dplyr::mutate(value2 = end-start)
    if(separation > 0){
      if(stranded){
        outlist <- outlist %>% 
          group_by(strand) %>% 
          bed_cluster(max_dist = as.numeric(separation)) %>% 
          ungroup() %>% 
          filter(!(duplicated(.id) | duplicated(.id, fromLast=TRUE))) 
      } else{
        outlist <- outlist %>%
          bed_cluster(max_dist = as.numeric(separation)) %>% 
          filter(!(duplicated(.id) | duplicated(.id, fromLast=TRUE))) 
      }
    }
    if(minsize > 0){
      outlist <- outlist %>% 
        filter(value2 >= as.numeric(minsize)) 
    }
    
    if(maxsize > 0){
      outlist <- outlist %>% 
        filter(value2 <= as.numeric(maxsize)) 
    }
    outlist %>% select(gene,chrom,start,end,strand)
  }

# sorts active gene list contain top % signal based on selected bins and file
FilterTop <-
  function(list_data,
           list_name,
           file_names,
           start_end_bin,
           start_end_label,
           mynum,
           topbottom) {
    if (is.null(file_names)) {
      showModal(modalDialog(
        title = "Information message",
        paste("No file selected to work on"),
        size = "s",
        easyClose = TRUE
      ))
      return(NULL)
    }
    lc <- 0
    outlist <- NULL
    lapply(file_names, function(j) {
      apply_bins <-
        semi_join(dplyr::filter(list_data$table_file, set == j), 
                  list_data$gene_file[[list_name]]$full, by = 'gene')  
      apply_bins <- group_by(apply_bins, gene) %>%
        dplyr::filter(bin %in% min(start_end_bin):max(start_end_bin)) %>%
        summarise(mysums = sum(abs(score), na.rm = TRUE),.groups="drop") %>%
        mutate(myper = as.numeric(strtrim(cume_dist(mysums), 5))) %>%
        arrange(desc(mysums))
      gene_count <- nrow(apply_bins)
      if (topbottom == "Top%") {
        num2 <- c(1, ceiling(gene_count * (mynum / 100)))
      } else if (topbottom == "Middle%") {
        if (mynum == 100) {
          num2 <- c(1, gene_count)
        } else {
          med <- median(apply_bins$myper)
          num2 <-
            c(count(apply_bins, myper >= max(med, mynum / 100))[[2]][2],
              count(apply_bins, myper <= min(med, (100 - mynum) / 100))[[2]][1])
        }
      } else {
        num2 <-
          c(ceiling((gene_count + 1) - (gene_count * (mynum / 100))), gene_count)
      }
      if (any(is.na(num2))) {
        num2 <-
          c(ceiling((gene_count) - (gene_count * max(.5, mynum / 100))), ceiling(gene_count * max(.5, mynum / 100)))
      }
      outlist2 <- dplyr::mutate(apply_bins,!!j := myper) %>%
        dplyr::select(gene,!!j) %>%
        slice(num2[1]:num2[2])
      if (lc > 0) {
        outlist <<- inner_join(outlist, outlist2, by = 'gene')
      } else {
        outlist <<- outlist2
      }
      lc <<- lc + 1
    })
    if (length(outlist$gene) == 0) {
      return(NULL)
    }
    old_names <- grep("^Filter", names(list_data$gene_file), value = T)
    if (length(old_names) > 3) {
      old_names <- old_names[!old_names %in% list_name]
      # remove old sort gene list keeping max 4
      list_data$gene_file[[first(old_names)]] <- NULL
      list_data$meta_data <- dplyr::filter(list_data$meta_data,
                                           gene_list != first(old_names))
    }
    topbottom2 <- paste(str_remove(topbottom,"%"), paste0(mynum, "%"))
    nick_name <-
      strtrim(gsub("(.{30})",
                   "\\1... ",
                   paste0("Filter ",topbottom2, "\nn = ", n_distinct(outlist$gene, na.rm = T))), 33)
    list_data$gene_file[[nick_name]]$full <- outlist
    list_data$gene_file[[nick_name]]$info <- tibble(loaded_info =
                                                      paste(
                                                        "Filter",
                                                        topbottom2,
                                                        start_end_label[1],
                                                        "to",
                                                        start_end_label[2],
                                                        "from",
                                                        list_name,
                                                        paste(file_names, collapse = " "),
                                                        Sys.Date(),
                                                        list_data$gene_file[[list_name]]$info
                                                      ),
                                                    save_name = gsub(" ", "_", paste("filter",str_remove(topbottom,"%"), Sys.Date(), sep = "_")),
                                                    col_info = "gene [ % rank(s) ]"
    )
    list_data$meta_data <- 
      distinct(bind_rows(list_data$meta_data,
                         list_data$meta_data %>% 
                           dplyr::filter(gene_list == names(list_data$gene_file)[1]) %>% 
                           dplyr::mutate(gene_list = nick_name,
                                         sub =  paste("Filter",
                                                      topbottom2,
                                                      start_end_label[1],
                                                      "to",
                                                      start_end_label[2]), 
                                         onoff = "0",
                                         count = paste0("n = ", n_distinct(outlist$gene, na.rm = T)),
                                         plot_legend = " ")))
    list_data
  }

# filters genes to have all bins above or below the mean or median
FilterAverage <-
  function(list_data,
           list_name,
           file_names,
           start_end_bin,
           start_end_label,
           mymath) { # mean, median
    if (is.null(file_names)) {
      showModal(modalDialog(
        title = "Information message",
        paste("No file selected to work on"),
        size = "s",
        easyClose = TRUE
      ))
      return(NULL)
    }
    lc <- 0
    outlist <- NULL
    lapply(file_names, function(j) {
      apply_bins <-
        semi_join(dplyr::filter(list_data$table_file, set == j), 
                  list_data$gene_file[[list_name]]$full, by = 'gene') %>% 
        dplyr::filter(bin %in% min(start_end_bin):max(start_end_bin)) %>% 
        filter(score != 0) 
      
      average_bins <- apply_bins %>%
        group_by(bin) %>%
        summarise(avg_score = get(mymath)(score, na.rm = TRUE), .groups = "drop")
      
      # Classify genes (only considering non-zero bins)
      gene_classification <- apply_bins %>%
        left_join(average_bins, by = "bin") %>%
        group_by(gene) %>% 
        summarise(
          classification = case_when(
            all(score >= avg_score) ~ "All Above",
            all(score <= avg_score) ~ "All Below",
            TRUE ~ "Mixed"
          ),
          .groups = "drop"
        )
      
      if (lc > 0) {
        outlist <<- full_join(outlist, gene_classification, by = 'gene') %>% 
          group_by(gene) %>% 
          mutate(classification = if_else(classification.x == classification.y,
                                          classification.x,
                                          "Mixed")) %>% 
          select(gene,classification) %>% ungroup()
      } else {
        outlist <<- gene_classification
      }
      lc <<- lc + 1
    })
    old_names <- grep("^Filter_all_bins", names(LIST_DATA$gene_file), value = T)
    if (length(old_names) > 0) {  # Check if ANY exist
      # remove old gene lists
      for (name in old_names) {
        list_data$gene_file[[name]] <- NULL
      }
      list_data$meta_data <- dplyr::filter(list_data$meta_data,
                                           !gene_list %in% old_names)
    }
    outlist_above <- outlist %>% filter(classification == "All Above")
    if (length(outlist_above$gene) > 0) {
      nick_name1 <-
        paste("Filter_all_bins_Above\nn =", n_distinct(outlist_above$gene, na.rm = T))
      # record for info
      list_data$gene_file[[nick_name1]]$full <- distinct(outlist_above,gene)
      list_data$gene_file[[nick_name1]]$info <- tibble(loaded_info =
                                                         paste("Filter_all_bins_Above", mymath,
                                                               "from",
                                                               paste(list_name, collapse = " and "),
                                                               Sys.Date()),
                                                       save_name = gsub(" ", "_", 
                                                                        paste("Filter_all_bins_Above=", 
                                                                              n_distinct(outlist_above$gene, na.rm = T), 
                                                                              Sys.Date(), sep = "_")),
                                                       col_info = "gene"
      )
      list_data$meta_data <- 
        distinct(bind_rows(list_data$meta_data,
                           list_data$meta_data %>% 
                             dplyr::filter(gene_list == names(list_data$gene_file)[1]) %>% 
                             dplyr::mutate(gene_list = nick_name1,
                                           sub =  paste("Filter_all_bins_Above"), 
                                           onoff = "0",
                                           plot_legend = " ")))
    }
    outlist_below <- outlist %>% filter(classification == "All Below")
    if (length(outlist_below$gene) > 0) {
      nick_name2 <-
        paste("Filter_all_bins_Below\nn =", n_distinct(outlist_below$gene, na.rm = T))
      # record for info
      list_data$gene_file[[nick_name2]]$full <- distinct(outlist_below,gene)
      list_data$gene_file[[nick_name2]]$info <- tibble(loaded_info =
                                                         paste("Filter_all_bins_Below", mymath,
                                                               "from",
                                                               paste(list_name, collapse = " and "),
                                                               Sys.Date()),
                                                       save_name = gsub(" ", "_", 
                                                                        paste("Filter_all_bins_Below=", 
                                                                              n_distinct(outlist_below$gene, na.rm = T), 
                                                                              Sys.Date(), sep = "_")),
                                                       col_info = "gene"
      )
      list_data$meta_data <- 
        distinct(bind_rows(list_data$meta_data,
                           list_data$meta_data %>% 
                             dplyr::filter(gene_list == names(list_data$gene_file)[1]) %>% 
                             dplyr::mutate(gene_list = nick_name2,
                                           sub =  paste("Filter_all_bins_Below"), 
                                           onoff = "0",
                                           plot_legend = " ")))
    }
    outlist_mix <- outlist %>% filter(classification == "Mixed")
    if (length(outlist_mix$gene) > 0) {
      nick_name2 <-
        paste("Filter_all_bins_Mixed\nn =", n_distinct(outlist_mix$gene, na.rm = T))
      # record for info
      list_data$gene_file[[nick_name2]]$full <- distinct(outlist_mix,gene)
      list_data$gene_file[[nick_name2]]$info <- tibble(loaded_info =
                                                         paste("Filter_all_bins_Mixed", mymath,
                                                               "from",
                                                               paste(list_name, collapse = " and "),
                                                               Sys.Date()),
                                                       save_name = gsub(" ", "_", 
                                                                        paste("Filter_all_bins_Mixed=", 
                                                                              n_distinct(outlist_mix$gene, na.rm = T), 
                                                                              Sys.Date(), sep = "_")),
                                                       col_info = "gene"
      )
      list_data$meta_data <- 
        distinct(bind_rows(list_data$meta_data,
                           list_data$meta_data %>% 
                             dplyr::filter(gene_list == names(list_data$gene_file)[1]) %>% 
                             dplyr::mutate(gene_list = nick_name2,
                                           sub =  paste("Filter_all_bins_Mixed"), 
                                           onoff = "0",
                                           plot_legend = " ")))
    }
    
    
    list_data
  }

# sort my percent
FilterPer <-
  function(list_data,
           list_name,
           file_names,
           start_end_bin,
           my_per,
           my_type,
           start_end_label) {
    if (is.null(file_names)) {
      showModal(modalDialog(
        title = "Information message",
        paste("No file selected to work on"),
        size = "s",
        easyClose = TRUE
      ))
      return(NULL)
    }
    list_data$table_file <- list_data$table_file 
    p_funs <- map(my_per/100, ~partial(quantile, probs = .x, na.rm = TRUE)) %>% 
      set_names(paste0("my_p_",seq_along(my_per)))
    gene_list <- list_data$gene_file[[list_name]]$full
    out_list <- list_data$table_file %>% 
      dplyr::filter(set %in% file_names) %>% 
      semi_join(.,gene_list,by="gene") %>% 
      dplyr::filter(bin %in% start_end_bin[1]:start_end_bin[2]) 
    
    out_per <- out_list %>%
      group_by(set,bin) %>% summarize_at(vars(score), p_funs) %>% ungroup()
    # if all == 0 finds the first point signal starts
    my_step <- .1
    while(sum(out_per$my_p_1,na.rm = T) == 0 & my_per[1] < 100){
      my_per[1] <- my_per[1] + my_step
      if(my_per[1] > 100){
        my_per[1] <- 99.9
      }
      p_funs <- map(my_per[1]/100, ~partial(quantile, probs = .x, na.rm = TRUE)) %>%
        set_names(paste0("my_p_",seq_along(my_per[1])))
      out_per <- out_list %>%
        group_by(set,bin) %>% summarize_at(vars(score), p_funs) %>% ungroup() %>% 
        rows_update(out_per,.,by=c("set","bin"))
      if(my_step < 1){
        my_step <- my_step + .1
      } else if(between(my_step,1,10)){
        my_step <- my_step + 2
      }else if(between(my_step,10,50)){
        my_step <- my_step + 10
      }else if(between(my_step,50,.100)){
        my_step <- my_step + 5
      } else {
        my_step <- my_step + 1
      }
      if(my_per[1] >= 99.9){
        my_per[1] <- 100
      }
    }
    if(my_type == "min%"){
      out_list <- full_join(out_list,out_per,by=c("bin","set")) %>%
        group_by(gene) %>% dplyr::filter(all(score >= my_p_1)) %>%
        filter(n_distinct(set)==length(file_names)) %>%
        ungroup() %>% distinct(gene)
      topbottom2 <- paste(str_remove(my_type,"%"), paste0(my_per[1], "%"))
    } else if(my_type == "max%"){
      out_list <- full_join(out_list,out_per,by=c("bin","set")) %>%
        group_by(gene) %>% dplyr::filter(all(score <= my_p_2)) %>%
        filter(n_distinct(set)==length(file_names)) %>%
        ungroup() %>% distinct(gene)
      topbottom2 <- paste(str_remove(my_type,"%"), paste0(my_per[2], "%"))
    } else {
      out_list <- full_join(out_list,out_per,by=c("bin","set")) %>%
        group_by(gene) %>% dplyr::filter(all(score >= my_p_1 & score <= my_p_2)) %>% 
        filter(n_distinct(set)==length(file_names)) %>%
        ungroup() %>% distinct(gene)
      topbottom2 <- paste(paste(str_remove(my_type,"%"), paste0(my_per[1], "%")),paste0(my_per[2], "%"),collapse = " and ")
    }
    if (length(out_list$gene) == 0) {
      return(NULL)
    }
    old_names <- grep("^Filter", names(list_data$gene_file), value = T)
    if (length(old_names) > 3) {
      old_names <- old_names[!old_names %in% list_name]
      # remove old sort gene list keeping 4
      list_data$gene_file[[first(old_names)]] <- NULL
      list_data$meta_data <- dplyr::filter(list_data$meta_data,
                                           gene_list != first(old_names))
    }
    nick_name <-
      strtrim(gsub("(.{30})",
                   "\\1... ",
                   paste0("Filter Prob ",topbottom2, "\nn = ", n_distinct(out_list$gene, na.rm = T))), 33)
    if(length(file_names) == 1){
      my_per2 <- seq(my_per[1],my_per[2]/2.1,length.out = 5)
      p_funs <- map(my_per2/100, ~partial(quantile, probs = .x, na.rm = TRUE)) %>% 
        set_names(my_per2)
      my_list <- list_data$table_file %>% 
        dplyr::filter(set == file_names) %>% 
        semi_join(.,gene_list,by="gene") %>% 
        dplyr::filter(bin %in% start_end_bin[1]:start_end_bin[2]) 
      out_per1 <- my_list %>%
        group_by(set,bin) %>% summarize_at(vars(score), p_funs) %>% ungroup() %>% 
        dplyr::mutate(across(where(is.double),as.character)) %>% 
        gather(.,key = set,value = "my_p_1",-bin,-set) %>% 
        dplyr::mutate(my_p_1=as.double(my_p_1))
      
      my_per2 <- seq(my_per[2]/2,my_per[2],length.out = 5)
      p_funs <- map(my_per2/100, ~partial(quantile, probs = .x, na.rm = TRUE)) %>% 
        set_names(my_per2)
      
      out_per2 <- my_list %>%
        group_by(set,bin) %>% summarize_at(vars(score), p_funs) %>% ungroup() %>% 
        dplyr::mutate(across(where(is.double),as.character)) %>% 
        gather(.,key = set,value = "my_p_2",-bin,-set) %>% 
        dplyr::mutate(my_p_2=as.double(my_p_2))
      out_list1 <- full_join(out_per1,out_per2,by=c("bin","set")) %>% 
        dplyr::mutate(set=paste0(round(as.numeric(set),2),"%"))
    } else {
      out_list1 <- list_data$table_file %>% 
        dplyr::filter(set %in% file_names) %>% 
        semi_join(.,gene_list,by="gene") %>% 
        full_join(.,out_per,by=c("bin","set")) %>% 
        replace_na(list(my_p_1 = 0, my_p_2 = 0)) %>% 
        dplyr::select(-gene,-score) 
    }
    
    list_data$gene_file[[nick_name]]$full <- out_list %>% dplyr::mutate(min=my_per[1],max=my_per[2])
    list_data$sortplot <- out_list1 %>% dplyr::mutate(set = gsub("(.{15})", "\\1\n", set))
    list_data$gene_file[[nick_name]]$info <- tibble(loaded_info =
                                                      paste(
                                                        "Filter Prob:",
                                                        topbottom2,
                                                        start_end_label[1],
                                                        "to",
                                                        start_end_label[2],
                                                        "from",
                                                        list_name,
                                                        paste(file_names, collapse = " "),
                                                        Sys.Date(),
                                                        list_data$gene_file[[list_name]]$info
                                                      ),
                                                    save_name = gsub(" ", "_", paste("filter",str_remove(topbottom2,"%"), Sys.Date(), sep = "_")),
                                                    col_info = "gene"
    )
    list_data$meta_data <-
      distinct(bind_rows(list_data$meta_data,
                         list_data$meta_data %>%
                           dplyr::filter(gene_list == names(list_data$gene_file)[1]) %>%
                           dplyr::mutate(gene_list = nick_name,
                                         sub =  paste("Filter Prob:",
                                                      topbottom2,
                                                      start_end_label[1],
                                                      "to",
                                                      start_end_label[2]),
                                         onoff = "0",
                                         count = paste0("n = ", n_distinct(out_list$gene, na.rm = T)),
                                         plot_legend = " ")))
    
    list_data
  }

# filter peaks
FilterPeak <-
  function(list_data,
           list_name,
           file_names,
           start_end_bin_peak,
           my_type,
           start_end_label_peak,
           peak_filter_num) {
    if(length(start_end_bin_peak)==1){
      start_end_bin_peak <- c(start_end_bin_peak,start_end_bin_peak)
    }
    gene_list <- list_data$gene_file[[list_name]]$full
    out_list <- list_data$table_file %>% 
      dplyr::filter(set %in% file_names) %>% 
      semi_join(.,gene_list,by="gene") %>% 
      mutate(score=abs(score)) 
    
    out_list <- out_list %>% 
      dplyr::filter(bin %in% start_end_bin_peak[1]:start_end_bin_peak[2]) 
    
    if(my_type == "peak"){
      out_gene <- out_list %>% 
        group_by(gene) %>% 
        filter(n_distinct(set)==length(file_names)) %>% 
        dplyr::filter(all(score<=peak_filter_num)) %>% 
        ungroup() %>% distinct(gene)
    } else {
      out_gene <- out_list %>% 
        group_by(gene) %>%
        filter(n_distinct(set)==length(file_names)) %>%
        dplyr::filter(!all(score<=peak_filter_num)) %>%
        ungroup() %>% distinct(gene)
    }
    if (length(out_gene$gene) == 0) {
      return(NULL)
    }
    old_names <- grep("^Filter", names(list_data$gene_file), value = T)
    if (length(old_names) > 3) {
      # don't remove file filtering on
      old_names <- old_names[!old_names %in% list_name]
      # remove old sort gene list keeping 4
      list_data$gene_file[[first(old_names)]] <- NULL
      list_data$meta_data <- dplyr::filter(list_data$meta_data,
                                           gene_list != first(old_names))
    }
    nick_name <-
      strtrim(gsub("(.{30})",
                   "\\1... ",
                   paste0("Filter ",my_type, "\nn = ", n_distinct(out_gene$gene, na.rm = T))), 33)
    list_data$gene_file[[nick_name]]$full <- out_gene
    list_data$gene_file[[nick_name]]$info <- tibble(loaded_info =
                                                      paste(
                                                        "Filter:",
                                                        my_type,
                                                        "peak",
                                                        start_end_label_peak[1],
                                                        "to",
                                                        start_end_label_peak[2],
                                                        "filter peaks with signal",
                                                        peak_filter_num,
                                                        "from",
                                                        list_name,
                                                        paste(file_names, collapse = " "),
                                                        Sys.Date(),
                                                        list_data$gene_file[[list_name]]$info
                                                      ),
                                                    save_name = gsub(" ", "_", paste("filter", my_type, Sys.Date(), sep = "_")),
                                                    col_info = "gene"
    )
    list_data$meta_data <-
      distinct(bind_rows(list_data$meta_data,
                         list_data$meta_data %>%
                           dplyr::filter(gene_list == names(list_data$gene_file)[1]) %>%
                           dplyr::mutate(gene_list = nick_name,
                                         sub =  paste("Filter:",
                                                      my_type,
                                                      "of signal",
                                                      peak_filter_num),
                                         onoff = "0",
                                         count = paste0("n = ", n_distinct(out_gene$gene, na.rm = T)),
                                         plot_legend = " ")))
    
    list_data
  }

# combined samples grouped together
MakeGroupFile <- 
  function(list_data,
           mymath = "mean") {
    group <- dplyr::filter(list_data$meta_data, set !=group) %>% distinct(.,group)
    for(i in group$group){
      myset <- list_data$meta_data %>% dplyr::filter(group == i) %>% 
        dplyr::distinct(set)
      if(n_distinct(myset$set) > 1){
        legend_nickname <- paste(mymath,i,sep = ":")
        new_gene_list <- list_data$table_file %>% dplyr::filter(set %in% myset$set) %>% 
          group_by(chrom,start,end,gene,strand,bin) %>% summarise(score=get(mymath)(score, na.rm = T),
                                                                  .groups="drop") %>% 
          dplyr::mutate(set=legend_nickname) %>% 
          replace_na(., list(score = 0))
        
        # adds meta data 
        list_data$table_file <- dplyr::filter(list_data$table_file, set != legend_nickname)
        list_data$meta_data <- dplyr::filter(list_data$meta_data, set != legend_nickname)
        list_data$table_file <- bind_rows(list_data$table_file, new_gene_list)
        list_data$meta_data <- distinct(bind_rows(list_data$meta_data,
                                                  list_data$meta_data %>%
                                                    dplyr::filter(set == myset$set[1]) %>%
                                                    dplyr::mutate(count = count,
                                                                  set = legend_nickname,
                                                                  group = legend_nickname,
                                                                  onoff = "0",
                                                                  sub = " ",
                                                                  plot_legend = " ")))
      }
      
      
    }
    
    return(list_data)
    
  }
# make a new normalized file by dividing one file by the other
MakeNormFile <-
  function(list_data,
           nom,
           dnom,
           gbyg,
           divzerofix,
           divzerofix2,
           addfiles,
           nickname) {
    # check 2 files have been selected
    if (nom == "" | dnom == "") {
      return(NULL)
    }
    # set up tool info and progress bar
    myname <- "bin_by_bin"
    # get data files
    if(dnom != "Multiply by -1"){
      nd <- list_data$table_file %>% dplyr::filter(set == nom | set== dnom) %>% 
        replace_na(., list(score = 0)) %>% group_by(gene) %>% filter(n_distinct(set)==n_distinct(c(nom,dnom))) %>% ungroup()
      if(nchar(nickname)<1){
        nickname <- paste(nom, addfiles, dnom,sep = " ")
      }
      # if min/2 find Na's and 0's, and replace
      if (divzerofix2) {
        myname <- paste0(myname, "_0/0->min/2")
        nd <- nd %>% 
          dplyr::mutate(score=if_else(set == dnom & score == 0, NA_real_, score)) 
        new_min_for_dom <- nd %>% dplyr::filter(set == dnom) %>% 
          summarise(my_min=min(score, na.rm = TRUE)/2)
        nd <-
          replace_na(nd, list(score = new_min_for_dom$my_min))
        nd <- nd %>% 
          dplyr::mutate(score=if_else(set == nom & score == 0, NA_real_, score)) 
        new_min_for_nom <- nd %>% dplyr::filter(set == nom) %>% 
          summarise(my_min=min(score, na.rm = TRUE)/2)
        nd <-
          replace_na(nd, list(score = new_min_for_nom$my_min))
      } else if (divzerofix) {
        nd <- nd %>% 
          dplyr::mutate(score=if_else(set == dnom & score == 0, NA_real_, score))
        myname <- paste0(myname, "_#/0->min/2")
        new_min_for_dom <- nd %>% dplyr::filter(set == dnom) %>% 
          summarise(my_min=min(score, na.rm = TRUE)/2)
        nd <-
          replace_na(nd, list(score = new_min_for_dom$my_min))
      }
      # files numbers are replaced with mean of bins if applied
      if (gbyg != "bin by bin") {
        myname <- "mean_of_bins"
        if (divzerofix) {
          myname <- paste0(myname, "_#/0->min/2")
        }
        if (divzerofix2) {
          myname <- paste0(myname, "_0/0->min/2")
        }
        nd <- nd %>% 
          group_by(bin, set) %>%
          dplyr::mutate(score = mean(abs(score), na.rm = TRUE)) %>% ungroup()
      }
      # applies custom norm factor(s)
      legend_nickname <- nickname
      if (addfiles == "+") {
        new_gene_list <- full_join(dplyr::filter(nd,set == nom), 
                                   dplyr::filter(nd,set == dnom), by = c("gene", "bin")) %>% 
          replace_na(., list(score = 0))
        new_gene_list <- transmute(
          new_gene_list,
          gene = gene,
          bin = bin,
          set = legend_nickname,
          score = abs(score.x) + abs(score.y)
        )
      } else if(addfiles == "-"){
        new_gene_list <- full_join(dplyr::filter(nd,set == nom), 
                                   dplyr::filter(nd,set == dnom), by = c("gene", "bin")) %>% 
          replace_na(., list(score = 0))
        new_gene_list <- transmute(
          new_gene_list,
          gene = gene,
          bin = bin,
          set = legend_nickname,
          score = abs(score.x) - abs(score.y)
        )
      } else {
        
        new_gene_list <- full_join(dplyr::filter(nd,set == nom), 
                                   dplyr::filter(nd,set == dnom), by = c("gene", "bin")) %>% 
          replace_na(., list(score = 0))
        # make gene list and do math
        legend_nickname <- paste0(nickname, ": ", myname)
        new_gene_list <- transmute(
          new_gene_list,
          gene = gene,
          bin = bin,
          set = legend_nickname,
          score = abs(score.x) / abs(score.y)
        ) %>% dplyr::mutate(score = na_if(score,Inf))
      }
      # output test
      if (n_distinct(new_gene_list$gene) < 1) {
        showModal(
          modalDialog(
            title = "Information message",
            " No genes left, try replacing Inf and/or bin by bin",
            size = "s",
            easyClose = TRUE
          )
        )
        return(NULL)
      }
      
      # adds meta data 
      list_data$table_file <- dplyr::filter(list_data$table_file, set != legend_nickname)
      list_data$meta_data <- dplyr::filter(list_data$meta_data, set != legend_nickname)
      list_data$table_file <- bind_rows(list_data$table_file, new_gene_list)
      list_data$meta_data <- distinct(bind_rows(list_data$meta_data,
                                                list_data$meta_data %>%
                                                  dplyr::filter(set == nom) %>%
                                                  dplyr::mutate(set = legend_nickname,
                                                                group = legend_nickname,
                                                                onoff = "0",
                                                                plot_legend = " ")))
    } else {
      list_data$table_file <- list_data$table_file %>%
        replace_na(., list(score = 0)) %>%
        dplyr::mutate(score=if_else(set == nom , score*-1, score))
      
      
    } 
    return(list_data)
  }

# Total, antijoin and innerjoined gene lists
IntersectGeneLists <-
  function(list_data, list_name) {
    if (is.null(list_name)) {
      return(NULL)
    }
    outlist <- NULL
    # grab selected gene list(s)
    lapply(list_name, function(j) {
      outlist[[j]] <<- list_data$gene_file[[j]]$full %>% 
        dplyr::select(gene) %>% 
        dplyr::mutate(set=j)
    })
    # collapses into one list
    outlist <- bind_rows(outlist)
    # remove any pre used data
    list_data$gene_file <- list_data$gene_file[!str_detect(names(list_data$gene_file),"^Gene_List_")]
    list_data$meta_data <- list_data$meta_data %>% dplyr::filter(!str_detect(gene_list,"^Gene_List_"))
    
    # record for info
    if (n_distinct(outlist$gene) > 0) {
      nick_name1 <-
        paste("Gene_List_Total\nn =", n_distinct(outlist$gene, na.rm = T))
      # record for info
      list_data$gene_file[[nick_name1]]$full <- distinct(outlist,gene)
      list_data$gene_file[[nick_name1]]$info <- tibble(loaded_info =
                                                         paste("Gene_List_Total",
                                                               "from",
                                                               paste(list_name, collapse = " and "),
                                                               Sys.Date()),
                                                       save_name = gsub(" ", "_", paste("gene_list_total_n=", n_distinct(outlist$gene, na.rm = T), Sys.Date(), sep = "_")),
                                                       col_info = "gene"
      )
      list_data$meta_data <- 
        distinct(bind_rows(list_data$meta_data,
                           list_data$meta_data %>% 
                             dplyr::filter(gene_list == names(list_data$gene_file)[1]) %>% 
                             dplyr::mutate(gene_list = nick_name1,
                                           sub =  paste("Gene_List_Total"), 
                                           onoff = "0",
                                           plot_legend = " ")))
    }
    innerjoined <- outlist %>% group_by(gene) %>% 
      filter(n_distinct(set)==length(list_name)) %>% 
      distinct(gene)
    if (n_distinct(innerjoined$gene) > 0) {
      nick_name1 <-
        paste("Gene_List_innerjoin\nn =", n_distinct(innerjoined$gene, na.rm = T))
      # record for info
      list_data$gene_file[[nick_name1]]$full <- innerjoined
      list_data$gene_file[[nick_name1]]$info <- tibble(loaded_info =
                                                         paste("Gene_List_innerjoin",
                                                               "from",
                                                               paste(list_name, collapse = " and "),
                                                               Sys.Date()),
                                                       save_name = gsub(" ", "_", paste("gene_list_innerjoin_n=", n_distinct(outlist$gene, na.rm = T), Sys.Date(), sep = "_")),
                                                       col_info = "gene"
      )
      list_data$meta_data <- 
        distinct(bind_rows(list_data$meta_data,
                           list_data$meta_data %>% 
                             dplyr::filter(gene_list == names(list_data$gene_file)[1]) %>% 
                             dplyr::mutate(gene_list = nick_name1,
                                           sub =  paste("Gene_List_innerjoin"), 
                                           onoff = "0",
                                           plot_legend = " ")))
      antijoin <- anti_join(distinct(outlist,gene), innerjoined, by = "gene")
      if (n_distinct(antijoin$gene) == 0) {
        antijoin <- distinct(outlist)
      }
      nick_name1 <-
        paste("Gene_List_antijoin\nn =", n_distinct(antijoin$gene, na.rm = T))
      # record for info
      list_data$gene_file[[nick_name1]]$full <- antijoin
      list_data$gene_file[[nick_name1]]$info <- tibble(loaded_info =
                                                         paste("Gene_List_antijoin",
                                                               "from",
                                                               paste(list_name, collapse = " and "),
                                                               Sys.Date()),
                                                       save_name = gsub(" ", "_", paste("gene_list_antijoin_n=", n_distinct(outlist$gene, na.rm = T), Sys.Date(), sep = "_")),
                                                       col_info = "gene"
      )
      list_data$meta_data <- 
        distinct(bind_rows(list_data$meta_data,
                           list_data$meta_data %>% 
                             dplyr::filter(gene_list == names(list_data$gene_file)[1]) %>% 
                             dplyr::mutate(gene_list = nick_name1,
                                           sub =  paste("Gene_List_antijoin"), 
                                           onoff = "0",
                                           plot_legend = " ")))
      
    }
    list_data
  }

# creates clusters using hclust.vector, from one active file
FindClusters <- function(list_data,
                         list_name,
                         clusterfile,
                         start_end_bin,
                         clustpattern="pattern") {
  
  if (clusterfile == "") {
    showModal(modalDialog(
      title = "Information message",
      paste("No file selected to work on"),
      size = "s",
      easyClose = TRUE
    ))
    return(NULL)
  }
  
  db <-
    semi_join(dplyr::filter(list_data$table_file, set == clusterfile), 
              list_data$gene_file[[list_name]]$full, by = 'gene') %>% 
    filter(bin %in% c(start_end_bin[1]:start_end_bin[2])) 
  
  # Check if we have data after filtering
  if(nrow(db) == 0) {
    showModal(modalDialog(
      title = "Error",
      "No data found after filtering. Check your bin range and gene list.",
      size = "s",
      easyClose = TRUE
    ))
    return(list_data)
  }
  
  matrix_df <- db %>% 
    group_by(gene, bin) %>% 
    summarise(value = mean(score), .groups = "drop") %>% 
    pivot_wider(names_from = bin, values_from = value) 
  
  gene_names <- matrix_df$gene
  matrix_data <- matrix_df %>% select(-gene) %>% as.matrix()
  
  # Handle any NAs that might appear
  if(any(is.na(matrix_data))) {
    cat("Warning: Found", sum(is.na(matrix_data)), "NA values, replacing with 0\n")
    matrix_data[is.na(matrix_data)] <- 0
  }
  
  # Remove genes with zero or near-zero variance
  gene_vars <- apply(matrix_data, 1, var, na.rm = TRUE)
  valid_genes <- gene_vars > 1e-10
  
  matrix_data_filtered <- matrix_data[valid_genes, ]
  gene_names_filtered <- gene_names[valid_genes]
  
  if(sum(!valid_genes) > 0) {
    cat("Removed", sum(!valid_genes), "genes with zero variance\n")
  }
  
  # Check if we have enough genes left to cluster
  if(nrow(matrix_data_filtered) < 2) {
    showModal(modalDialog(
      title = "Error",
      "Not enough genes with variance to cluster (need at least 2).",
      size = "s",
      easyClose = TRUE
    ))
    return(list_data)
  }
  
  list_data$clust <- list()
  
  if(clustpattern == "expression") {
    # Focus on expression levels (Euclidean distance)
    list_data$clust$cm <- 
      hclust(dist(matrix_data_filtered), method = "ward.D2")
  } else {
    # Focus on pattern similarity (correlation distance)
    cor_matrix <- cor(t(matrix_data_filtered), use = "pairwise.complete.obs")
    cor_dist <- as.dist(1 - cor_matrix)
    list_data$clust$cm <-
      hclust(cor_dist, method = "ward.D2")
  }
  
  list_data$clust$full <- tibble(gene = gene_names_filtered)
  #list_data$clust$matrix_data <- matrix_data_filtered  # Save for later visualization
  #list_data$clust$method <- clustpattern  # Remember which method was used
  
  list_data
}

# Pull out the number of groups of clusters 2-10
ClusterNumList <- function(list_data,
                           list_name,
                           clusterfile,
                           start_end_label,
                           my_num) {
  # print("cutree")
  if (is_empty(list_data$clust) | clusterfile == "") {
    showModal(modalDialog(
      title = "Information message",
      paste("No file selected to work on"),
      size = "s",
      easyClose = TRUE
    ))
    return(NULL)
  }
  if (n_distinct(LIST_DATA$clust$full) < as.numeric(my_num)) {
    showModal(modalDialog(
      title = "Information message",
      paste("Can't make more clusters than number of genes"),
      size = "s",
      easyClose = TRUE
    ))
    return(NULL)
  }
  list_data$gene_file <- list_data$gene_file[!str_detect(names(list_data$gene_file),"^Cluster_")]
  list_data$meta_data <- list_data$meta_data %>% dplyr::filter(!str_detect(gene_list,"^Cluster_"))
  gene_list <-
    dplyr::mutate(list_data$clust$full, cm = cutree(list_data$clust$cm, my_num))
  for (nn in 1:my_num) {
    outlist <- dplyr::filter(gene_list, cm == nn)
    nick_name <-
      paste(paste0("Cluster_", nn, "\nn ="), n_distinct(outlist$gene, na.rm = T))
    list_data$gene_file[[nick_name]]$full <- dplyr::select(outlist, gene)
    list_data$gene_file[[nick_name]]$info <- tibble(loaded_info =
                                                      paste(
                                                        nick_name,
                                                        start_end_label[1],
                                                        "to",
                                                        start_end_label[2],
                                                        "from",
                                                        list_name,
                                                        clusterfile,
                                                        my_num,
                                                        "Cluster_",
                                                        "total",
                                                        Sys.Date()
                                                      ),
                                                    save_name = gsub(" ", "_", paste("cluster", nn, "of", my_num, Sys.Date(), sep = "_")),
                                                    col_info = "gene"
    )
    list_data$meta_data <- 
      distinct(bind_rows(list_data$meta_data,
                         list_data$meta_data %>% 
                           dplyr::filter(gene_list == names(list_data$gene_file)[1]) %>% 
                           dplyr::mutate(gene_list = nick_name,
                                         sub =  paste(
                                           "Cluster_",
                                           "by",
                                           my_num,
                                           "from",
                                           list_name
                                         ), 
                                         onoff = "0",
                                         count = paste0("n = ", n_distinct(outlist$gene, na.rm = T)),
                                         plot_legend = " ")))
  }
  list_data
}

# finds 2 - 4 groups from the one active file, plotting the patterns and displaying the gene lists
FindGroups <- function(list_data,
                       list_name,
                       groupiesfile,
                       start_end_bin) {
  if (groupiesfile == "") {
    showModal(modalDialog(
      title = "Information message",
      paste("No file selected to work on"),
      size = "s",
      easyClose = TRUE
    ))
    return(NULL)
  }
  
  setProgress(1, detail = paste("gathering data"))
  db <- semi_join(dplyr::filter(list_data$table_file, set == groupiesfile),
                  list_data$gene_file[[list_name]]$full, by = 'gene')
  setProgress(2, detail = "finding groups")
  list_data$groupies <- list()
  list_data$groupies$full <- group_by(db, gene) %>%
    dplyr::filter(bin %in% c(start_end_bin[1]:start_end_bin[2])) %>%
    summarise(cm = sum(score, na.rm = TRUE),.groups="drop")
  list_data
}

# Pull out the number of groups 
GroupsNumList <- function(list_data,
                          list_name,
                          groupiesfile,
                          start_end_label,
                          my_num) {
  # print("ntile")
  if (is_empty(list_data$groupies) | groupiesfile == "") {
    showModal(modalDialog(
      title = "Information message",
      paste("No file selected to work on"),
      size = "s",
      easyClose = TRUE
    ))
    return(NULL)
  }
  if (n_distinct(LIST_DATA$groupies$full) < as.numeric(my_num)) {
    showModal(modalDialog(
      title = "Information message",
      paste("Can't make more groups than number of genes"),
      size = "s",
      easyClose = TRUE
    ))
    return(NULL)
  }
  list_data$gene_file <- list_data$gene_file[!str_detect(names(list_data$gene_file),"^Groups_")]
  list_data$meta_data <- list_data$meta_data %>% dplyr::filter(!str_detect(gene_list,"^Groups_"))
  gene_list <-
    dplyr::mutate(list_data$groupies$full, cm = ntile(list_data$groupies$full$cm, as.numeric(my_num)))
  for (nn in 1:my_num) {
    outlist <- dplyr::filter(gene_list, cm == nn)
    nick_name <-
      paste(paste0("Groups_", nn, "\nn ="), n_distinct(outlist$gene, na.rm = T))
    list_data$gene_file[[nick_name]]$full <- dplyr::select(outlist, gene)
    list_data$gene_file[[nick_name]]$info <- tibble(loaded_info =
                                                      paste(
                                                        nick_name,
                                                        start_end_label[1],
                                                        "to",
                                                        start_end_label[2],
                                                        "from",
                                                        list_name,
                                                        groupiesfile,
                                                        my_num,
                                                        "Groups_",
                                                        "total",
                                                        Sys.Date()
                                                      ),
                                                    save_name = gsub(" ", "_", paste("groups", nn, "of", my_num, Sys.Date(), sep = "_")),
                                                    col_info = "gene"
    )
    list_data$meta_data <- 
      distinct(bind_rows(list_data$meta_data,
                         list_data$meta_data %>% 
                           dplyr::filter(gene_list == names(list_data$gene_file)[1]) %>% 
                           dplyr::mutate(gene_list = nick_name,
                                         sub =  paste(
                                           "Groups_",
                                           "by",
                                           my_num,
                                           "from",
                                           list_name
                                         ), 
                                         onoff = "0",
                                         count = paste0("n = ", n_distinct(outlist$gene, na.rm = T)),
                                         plot_legend = " ")))
  }
  list_data
}

# a[1]/b[2] or (a[1]/a[2])/(b[1]/b[2]) make gene list
CompareRatios <-
  function(list_data,
           list_name,
           ratio1file,
           ratio2file,
           startend1_bin,
           startend1_label,
           startend2_bin,
           startend2_label,
           my_num,
           divzerofix,
           normbin = "NA",
           normlabel = "NA") {
    if (ratio1file == "") {
      showModal(modalDialog(
        title = "Information message",
        paste("No file selected to work on"),
        size = "s",
        easyClose = TRUE
      ))
      return()
    }
    # Check if the variable is numeric and has 1 or 2 elements
    if (is.numeric(startend2_bin)) {
      if (length(startend2_bin) == 1) {
        startend2_bin <- c(startend2_bin, startend2_bin)
      }  else if (identical(startend2_bin, numeric(0))) {
        startend2_bin <- c(0,0)
      } else {
        print("startend2_bin does not meet the criteria.")
      }
    }
    if(length(startend1_bin) == 1){
      startend1_bin <- c(startend1_bin, startend1_bin)
    }
    start1_bin <- startend1_bin[1]
    start2_bin <- startend2_bin[1]
    end1_bin <- startend1_bin[2]
    end2_bin <- startend2_bin[2]
    outlist <- NULL
    if (ratio2file == "None" | ratio2file == "") {
      if(start2_bin == 0){
        showModal(modalDialog(
          title = "Information message",
          paste("no file or bins to compare to"),
          size = "s",
          easyClose = TRUE
        ))
        return()
      }
      ratiofile <- ratio1file
      ratio2file <- paste0(ratio1file,
                           "[", startend1_label[1], ":", startend1_label[2],
                           "]/[", startend2_label[1], ":", startend2_label[2], "]")
      ratiosub <- paste0("\n",ratio2file)
      ratio2file <- str_remove_all(ratio2file,"\n")
    } else {
      ratiosub <- paste0("\n",ratio1file," / \n", ratio2file)
      ratiofile <- c(ratio1file, ratio2file)
      ratio2file <- paste0(ratio1file,
                           "[", startend1_label[1], ":", startend1_label[2],
                           "]/[", startend2_label[1], ":", startend2_label[2], "]/",
                           ratio2file,
                           "[", startend1_label[1], ":", startend1_label[2],
                           "]/[", startend2_label[1], ":", startend2_label[2], "]") %>% 
        str_remove_all(.,"\n")
    }
    lc <- 0
    lapply(ratiofile, function(j) {
      db <-
        semi_join(dplyr::filter(list_data$table_file, set == j), 
                  list_data$gene_file[[list_name]]$full, by = 'gene') 
      if (normlabel != "NA") {
        db <- group_by(db, gene) %>%
          arrange(bin) %>% 
          dplyr::mutate(score = score / nth(score, normbin))
      }
      db <- group_by(db, gene) %>%
        summarise(sum1 = sum(score[start1_bin:end1_bin],	na.rm = T),
                  sum2 = sum(score[start2_bin:end2_bin],	na.rm = T),.groups="drop") 
      # if min/2 find Na's and 0's, and replace
      if(start2_bin == 0){
        db$sum2 <- 1
      }
      if (divzerofix) {
        db$sum2 <- na_if(db$sum2, 0)
        new_min <-
          min(db$sum2, na.rm = TRUE) / 2
        db <-
          replace_na(db, list(sum2 = new_min))
      }
      lc <<- lc + 1
      outlist[[lc]] <<-
        transmute(db, gene = gene, Ratio = sum1 / sum2) %>%
        dplyr::mutate(Ratio = na_if(Ratio,Inf))%>%
        dplyr::mutate(Ratio = na_if(Ratio,-Inf)) %>% dplyr::select(gene, Ratio)
      
      if (lc > 1) {
        if (divzerofix) {
          outlist[[2]]$Ratio <- na_if(outlist[[2]]$Ratio, 0)
          outlist[[2]] <-
            replace_na(outlist[[2]], list(Ratio = new_min))
          outlist[[1]] <<-
            inner_join(outlist[[1]], outlist[[2]], by = 'gene') %>%
            transmute(gene = gene, Ratio = Ratio.x / Ratio.y) %>%
            dplyr::mutate(Ratio = na_if(Ratio,Inf))%>%
            dplyr::mutate(Ratio = na_if(Ratio,-Inf)) %>% dplyr::select(gene, Ratio)
        } else {
          outlist[[1]] <<- 
            inner_join(outlist[[1]], outlist[[2]], by = 'gene') %>%
            transmute(gene = gene, Ratio = Ratio.x / Ratio.y) %>%
            dplyr::mutate(Ratio = na_if(Ratio,Inf)) %>%
            dplyr::mutate(Ratio = na_if(Ratio,-Inf)) %>% dplyr::select(gene, Ratio)
        }
      }
    })
    
    if(length(ratiofile) == 2 & all(str_detect(ratiofile,"^mean:"))){
      db <- list()
      ratiofile <- str_replace_all(ratiofile,":","|")  %>% str_remove_all(.,"\n") %>% str_remove_all(.,"mean\\|")
      for(i in seq_along(ratiofile)){
        db[[i]] <-
          semi_join(dplyr::filter(list_data$table_file, str_detect(set,ratiofile[i]) & !str_detect(set,"^mean:")), 
                    outlist[[1]], by = 'gene') %>% group_by(gene,set) %>%
          summarise(sum1 = sum(score[start1_bin:end1_bin],	na.rm = T),
                    sum2 = sum(score[start2_bin:end2_bin],	na.rm = T),.groups="drop") 
        
        if(start2_bin == 0){
          db[[i]]$sum2 <- 1
        }
        if (divzerofix) {
          db[[i]]$sum2 <- na_if(db[[i]]$sum2, 0)
          new_min <-
            min(db[[i]]$sum2, na.rm = TRUE) / 2
          db[[i]] <-
            replace_na(db[[i]], list(sum2 = new_min))
        }
        
        db[[i]] <- db[[i]] %>% transmute(., gene = gene, set=set, score = sum1 / sum2) %>%
          dplyr::mutate(score = na_if(score,Inf)) %>%
          dplyr::mutate(score = na_if(score,-Inf)) %>% 
          pivot_wider(names_from = set,values_from = score,values_fill = 0) 
      }
      
      if (divzerofix) {
        db[[2]] <- db[[2]] %>%  mutate(across(-gene, ~ na_if(.x, 0))) %>% 
          mutate(across(-gene, ~ replace_na(.x, new_min)))
      }
      combined_data <- full_join(db[[1]],db[[2]],by="gene") %>% 
        mutate(across(everything(), ~ replace_na(.x, 0)))
      
      # Calculate perform t-test for each gene
      suppressWarnings(outlist[[1]] <- combined_data %>% 
                         # Rowwise operation for calculating p-values
                         rowwise() %>%
                         mutate(p_value = tryCatch(
                           {
                             wilcox.test(
                               select(cur_data(), matches(ratiofile[1])) %>% unlist(),
                               select(cur_data(), matches(ratiofile[2])) %>% unlist()
                             )$p.value
                           },
                           error = function(e) 1  # Return 1 if an error occurs
                         )) %>% 
                         ungroup() %>%
                         mutate(adj_p_value = p.adjust(p_value, method = "BH")) %>% 
                         full_join(outlist[[1]],.,by="gene"))
      
      
    }
    #remove old info
    list_data$gene_file <- list_data$gene_file[!str_detect(names(list_data$gene_file),"^Ratio_")]
    list_data$meta_data <- list_data$meta_data %>% dplyr::filter(!str_detect(gene_list,"^Ratio_"))
    if(my_num < 0){
      my_num <- 1/my_num
    }
    nick_name <- NULL
    if(my_num != 0){
      upratio <- dplyr::filter(outlist[[1]], Ratio > my_num)
    } else {
      upratio <- NULL
    }
    
    if (n_distinct(upratio$gene) > 0) {
      nick_name1 <-
        paste("Ratio_Up_file1\nn =", n_distinct(upratio$gene, na.rm = T))
      nick_name <- c(nick_name, nick_name1)
      list_data$gene_file[[nick_name1]]$full <- upratio 
      list_data$gene_file[[nick_name1]]$info <- tibble(loaded_info =
                                                         paste(
                                                           "Ratio_Up",
                                                           ratio2file,
                                                           "fold change cut off >",
                                                           my_num,
                                                           divzerofix,
                                                           "from",
                                                           list_name,
                                                           "gene list",
                                                           Sys.Date()
                                                         ),
                                                       save_name = gsub(" ", "_", paste("ratios_greater_than_fold_cut_off", my_num, Sys.Date(), sep = "_")),
                                                       col_info = "gene file1/file2"
      )
      list_data$meta_data <- 
        distinct(bind_rows(list_data$meta_data,
                           list_data$meta_data %>% 
                             dplyr::filter(gene_list == names(list_data$gene_file)[1]) %>% 
                             dplyr::mutate(gene_list = nick_name1,
                                           sub =  paste(
                                             ratiosub,
                                             "\nfold change cut off",
                                             my_num
                                           ), 
                                           onoff = "0",
                                           count = paste0("n = ", n_distinct(upratio$gene, na.rm = T)),
                                           plot_legend = " ")))
    }
    if(my_num != 0){
      upratio <- dplyr::filter(outlist[[1]], Ratio < 1 / my_num & Ratio != 0)
    } else {
      upratio <- NULL
    } 
    if (n_distinct(upratio$gene) > 0) {
      nick_name2 <-
        paste("Ratio_Down_file1\nn =", n_distinct(upratio$gene, na.rm = T))
      nick_name <- c(nick_name, nick_name2)
      list_data$gene_file[[nick_name2]]$full <- upratio
      list_data$gene_file[[nick_name2]]$info <- tibble(loaded_info =
                                                         paste(
                                                           "Ratio_Down",
                                                           ratio2file,
                                                           "fold change cut off",
                                                           my_num,
                                                           divzerofix,
                                                           "from",
                                                           list_name,
                                                           "gene list",
                                                           Sys.Date()
                                                         ),
                                                       save_name = gsub(" ", "_", paste("ratios_less_than_fold_cut_off", my_num, Sys.Date(), sep = "_")),
                                                       col_info = "gene file1/file2"
      )
      list_data$meta_data <- 
        distinct(bind_rows(list_data$meta_data,
                           list_data$meta_data %>% 
                             dplyr::filter(gene_list == names(list_data$gene_file)[1]) %>% 
                             dplyr::mutate(gene_list = nick_name2,
                                           sub =  paste(
                                             ratiosub,
                                             "\nfold change cut off",
                                             my_num
                                           ), 
                                           onoff = "0",
                                           count = paste0("n = ", n_distinct(upratio$gene, na.rm = T)),
                                           plot_legend = " ")))
    }
    if(my_num != 0){
      upratio <-
        dplyr::filter(outlist[[1]], Ratio <= my_num &
                        Ratio >= 1 / my_num | Ratio == 0)
    } else {
      upratio <- outlist[[1]]
    }
    
    if (n_distinct(upratio$gene) > 0) {
      nick_name3 <-
        paste("Ratio_No_Diff\nn =", n_distinct(upratio$gene, na.rm = T))
      nick_name <- c(nick_name, nick_name3)
      list_data$gene_file[[nick_name3]]$full <- upratio
      list_data$gene_file[[nick_name3]]$info <- tibble(loaded_info =
                                                         paste(
                                                           "Ratio_No_Diff",
                                                           ratio2file,
                                                           "fold change cut off",
                                                           my_num,
                                                           divzerofix,
                                                           "from",
                                                           list_name,
                                                           "gene list",
                                                           Sys.Date()
                                                         ),
                                                       save_name = gsub(" ", "_", paste("ratio_No_Diff_fold_cut_off", my_num, Sys.Date(), sep = "_")),
                                                       col_info = "gene file1/file2"
      )
      list_data$meta_data <- 
        distinct(bind_rows(list_data$meta_data,
                           list_data$meta_data %>% 
                             dplyr::filter(gene_list == names(list_data$gene_file)[1]) %>% 
                             dplyr::mutate(gene_list = nick_name3,
                                           sub =  paste(
                                             ratiosub,
                                             "\nfold change cut off",
                                             my_num
                                           ), 
                                           onoff = "0",
                                           count = paste0("n = ", n_distinct(upratio$gene, na.rm = T)),
                                           plot_legend = " ")))
    }
    list_data$boxRatio <- NULL
    for (nn in nick_name) {
      
      list_data$boxRatio <- bind_rows(list_data$boxRatio,list_data$gene_file[[nn]]$full %>% dplyr::mutate(set=nn))
    }
    list_data
  }

# Cumulative Distribution data prep "PI / EI"
CumulativeDistribution <-
  function(list_data,
           onoffs,
           startend1_bin,
           startend1_label,
           startend2_bin,
           startend2_label,
           legend_brake=20,legend_brake_size=5) {
    # print("cdf function")
    if(length(startend1_bin) == 1){
      startend1_bin <- c(startend1_bin,startend1_bin)
    }
    if(length(startend2_bin) == 1){
      startend2_bin <- c(startend2_bin,startend2_bin)
    }
    if (is.null(onoffs)) {
      showModal(modalDialog(
        title = "Information message",
        paste("No file selected to work on"),
        size = "s",
        easyClose = TRUE
      ))
      return()
    }
    # remove old data sets
    list_data$gene_file <- list_data$gene_file[!str_detect(names(list_data$gene_file),"^CDF")]
    list_data$meta_data <- list_data$meta_data %>% dplyr::filter(!str_detect(gene_list,"^CDF"))
    outlist <- NULL
    for (list_name in names(onoffs)) {
      # Complete within gene list and sum regions
      tf <- dplyr::filter(list_data$table_file, set %in% onoffs[[list_name]]) %>% 
        semi_join(., 
                  list_data$gene_file[[list_name]]$full, by = 'gene') 
      tf <- tf %>% dplyr::filter(bin == 1) %>% 
        group_by(gene) %>% 
        filter(n_distinct(set)==n_distinct(tf$set)) %>% 
        distinct(gene) %>% ungroup() %>% 
        semi_join(tf, ., by = 'gene')
      outlist[[list_name]] <- tf %>% 
        group_by(gene,set) %>%
        summarise(sum1 = mean(score[startend1_bin[1]:startend1_bin[2]],	na.rm = T),
                  sum2 = mean(score[startend2_bin[1]:startend2_bin[2]],	na.rm = T),.groups="drop") %>%
        dplyr::mutate(., value = sum1 / sum2) %>% 
        group_by(gene) %>% 
        dplyr::filter(!any(is.na(value))) %>%
        ungroup() %>% 
        dplyr::mutate(value=log2(value)) %>% 
        dplyr::mutate(value = na_if(value,Inf)) %>% 
        dplyr::mutate(value = na_if(value,-Inf)) %>% 
        group_by(gene) %>% 
        dplyr::filter(!any(is.na(value))) %>% ungroup() %>% 
        group_by(., set) %>%
        arrange(value) %>%
        dplyr::transmute(
          gene = gene,
          bin = row_number(),
          set = set,
          plot_legend = paste(list_name, "-", as_tibble(insert_line_breaks(set,legend_brake,legend_brake_size))$value),
          value = value
        ) %>%
        ungroup()
    }
    
    # unlist and binds all together
    outlist <- bind_rows(outlist) %>% distinct() %>% arrange(bin)
    # removes top and bottom %
    if (sum(startend1_bin) > sum(startend2_bin)) {
      use_header <- "Log2 EI Cumulative plot"
    } else {
      use_header <- "Log2 PI Cumulative plot"
    }
    if (n_distinct(outlist$gene) > 0) {
      nick_name1 <- paste0("CDF ", use_header)
      list_data$gene_file[[nick_name1]]$full <- outlist
      list_data$gene_file[[nick_name1]]$info <- tibble(loaded_info =
                                                         paste(
                                                           use_header,
                                                           "CDF",
                                                           startend1_label[1],
                                                           "to",
                                                           startend1_label[2],
                                                           "/",
                                                           startend2_label[1],
                                                           "to",
                                                           startend2_label[2],
                                                           "from",
                                                           names(onoffs),
                                                           "gene list(s)",
                                                           paste(distinct(outlist, plot_legend), collapse = " "),
                                                           Sys.Date()
                                                         ),
                                                       save_name = gsub(" ", "_", paste("genelist_CDF", Sys.Date(), sep = "_")),
                                                       col_info = "gene Rank_order sample, plot_legend, PI/EI"
      )
    } else {
      nick_name1 <- paste("CDF n = 0")
    }
    
    for (list_name in names(onoffs)) {
      list_data$meta_data <- 
        distinct(bind_rows(list_data$meta_data,
                           list_data$meta_data %>% 
                             dplyr::filter(gene_list == list_name &
                                             set %in% onoffs[[list_name]]) %>% 
                             dplyr::mutate(gene_list = nick_name1,
                                           sub =  paste(
                                             "CDF from",
                                             list_name
                                           ), 
                                           onoff = "0",
                                           count = paste("n =", outlist %>% dplyr::filter(grepl(list_name,plot_legend)) %>% 
                                                           summarise(n=n_distinct(bin))),
                                           plot_legend = paste(list_name, "-", as_tibble(insert_line_breaks(set,legend_brake,legend_brake_size))$value),
                                           myheader = use_header)))
    }
    list_data
  }
# CDG ggplot function
GGplotC <-
  function(df2,
           plot_options,
           use_header,
           plot_range) {
    # print("ggplot CDF")
    use_col <- plot_options$mycol
    names(use_col) <- plot_options$set
    legend_space <- max(1, (lengths(strsplit(
      plot_options$set, "\n"
    ))))
    gp <- ggplot(df2, aes(value, color = set)) +
      stat_ecdf(show.legend = TRUE, linewidth = 1.8) +
      scale_color_manual(name = "Sample", values = use_col) +
      ylab("Fraction of genes") +
      ggtitle(use_header) +
      theme_bw() +
      theme(legend.title = element_blank()) +
      theme(axis.title.y = element_text(size =  15)) +
      theme(axis.title.x = element_text(size =  13, vjust = .5)) +
      theme(axis.text.x = element_text(
        size = 12,
        angle = -45,
        hjust = .1,
        vjust = .9,
        face = 'bold'
      )) +
      theme(
        legend.title = element_blank(),
        legend.key = element_rect(linewidth = 5, color = 'white'),
        legend.key.height = unit(legend_space, "line"),
        legend.text = element_text(size = 10)
      ) +
      coord_cartesian(xlim = plot_range)
    suppressMessages(print(gp))
    return(suppressMessages(gp))
  }

# P(W > q) for the limiting Cramer-von Mises distribution (Anderson & Darling 1952)
CvMLimitP <- function(q) {
  if (!is.finite(q) || q <= 0) return(1)
  j <- 0:max(100, ceiling(sqrt(640 * q) / 4) + 5)
  z <- (4 * j + 1)^2 / (16 * q)
  # exp(-z) * besselK(z, 1/4), computed from the scaled form to avoid underflow
  terms <- exp(lgamma(j + 0.5) - lgamma(0.5) - lgamma(j + 1)) *
    sqrt(4 * j + 1) * exp(-2 * z) * besselK(z, 1 / 4, expon.scaled = TRUE)
  min(1, max(0, 1 - sum(terms, na.rm = TRUE) / (pi * sqrt(q))))
}

# Two-sample Cramer-von Mises test, compares the whole CDF (genome-wide shift)
# T = N*M/(N+M)^2 * sum over pooled values of (F_x - F_y)^2 (Anderson 1962)
CvMTwoSample <- function(x, y) {
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  n <- length(x)
  m <- length(y)
  if (n < 2 || m < 2) {
    return(list(statistic = NA_real_, p.value = NA_real_))
  }
  z <- c(x, y)
  stat <- n * m / (n + m)^2 * sum((ecdf(x)(z) - ecdf(y)(z))^2)
  list(statistic = stat, p.value = CvMLimitP(stat))
}

# p-value label, same style as the CDF header
FormatPvalue <- function(p) {
  if (is.na(p)) {
    "NA"
  } else if (p < 2.2e-16) {
    "< 2.2e-16"
  } else {
    format(p, digits = 3, scientific = TRUE)
  }
}

# Wilcoxon test and median change of Log2 PI/EI between two sets of the CDF table.
# Paired (signed rank) when both sets hold the same genes, otherwise rank sum.
# Change is set2 - set1 on the log2 scale.
PIScatterStats <- function(df, set1, set2) {
  a <- dplyr::filter(df, set == set1)
  b <- dplyr::filter(df, set == set2)
  paired <- anyDuplicated(a$gene) == 0 && anyDuplicated(b$gene) == 0 &&
    setequal(a$gene, b$gene)
  if (paired) {
    m <- inner_join(
      dplyr::transmute(a, gene, v1 = value),
      dplyr::transmute(b, gene, v2 = value),
      by = "gene"
    )
    p <- tryCatch(
      suppressWarnings(wilcox.test(m$v2, m$v1, paired = TRUE, exact = FALSE)$p.value),
      error = function(e) NA_real_
    )
    change <- median(m$v2 - m$v1, na.rm = TRUE)
  } else {
    p <- tryCatch(
      suppressWarnings(wilcox.test(b$value, a$value, exact = FALSE)$p.value),
      error = function(e) NA_real_
    )
    change <- median(b$value, na.rm = TRUE) - median(a$value, na.rm = TRUE)
  }
  list(p.value = p, change = change, paired = paired)
}

# CDF dot plot, Log2 PI/EI per gene with a sample legend and, when
# `medians` (columns set, med) is given, a second legend with the median values
GGscatterPI <-
  function(df2,
           plot_options,
           plot_range,
           title = NULL,
           subtitle = NULL,
           medians = NULL) {
    use_col <- plot_options$mycol
    names(use_col) <- plot_options$set
    legend_space <- max(1, (lengths(strsplit(plot_options$set, "\n"))))
    legend_theme <- theme(
      legend.position = "right",
      legend.title = element_blank(),
      legend.key = element_rect(color = 'white'),
      legend.key.height = unit(legend_space, "line"),
      legend.text = element_text(size = 10)
    )
    gp <- ggscatter(df2 %>% arrange(value), y = "value", x = "gene", color = "set",
                    alpha = .8,
                    title = title, subtitle = subtitle,
                    ylim = plot_range) +
      scale_color_manual(values = use_col, breaks = plot_options$set) +
      rremove("x.text") + legend_theme
    if (is.null(medians)) {
      return(gp)
    }
    medians <- medians[match(plot_options$set, medians$set), ]
    medians <- medians[!is.na(medians$set), ]
    medians$set <- factor(medians$set, levels = plot_options$set)
    # black underlay and thick dashed colored line so the median stands out
    gp <- gp +
      geom_hline(data = medians, aes(yintercept = med),
                 color = "black", linewidth = 2.1) +
      geom_hline(data = medians, aes(yintercept = med, color = set),
                 linetype = "dashed", linewidth = 1.5, show.legend = FALSE)
    # second legend: median values color coded to the samples
    med_key <- ggplot() +
      geom_hline(data = medians, aes(yintercept = med, color = set),
                 linetype = "dashed", linewidth = 1.6) +
      scale_color_manual(name = "Median log2",
                         values = use_col,
                         breaks = medians$set,
                         labels = sprintf("%.2f", medians$med)) +
      theme_bw() + legend_theme +
      theme(legend.title = element_text(size = 11, face = "bold"),
            legend.key.height = unit(1.5, "line"),
            legend.text = element_text(size = 12, face = "bold"))
    leg_samples <- cowplot::get_legend(gp)
    leg_median <- cowplot::get_legend(med_key)
    cowplot::plot_grid(
      gp + theme(legend.position = "none"),
      cowplot::plot_grid(leg_samples, leg_median, ncol = 1, align = "v"),
      nrow = 1, rel_widths = c(4, 1.3))
  }

# AUC using the trapezoidal rule
AUC <- function(y){
  n <- length(y)
  0.5*(y[1]+y[n]+2*sum(y[-c(1,n)]))
}

# ggplot colors
gg_color_hue <- function(n) {
  hues = seq(15, 375, length = n + 1)
  hcl(h = hues, l = 65, c = 100)[1:n]
}
