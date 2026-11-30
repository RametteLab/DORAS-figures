## Mapping infos of the reads
## Libraries ####
library(tidyverse)
library(data.table)
library(lubridate)
library(scales)
library(ggpubr)
## Time infos
# path_all_mapped <- "/storage/NGS_RnD_analyses/20220404_x1_EXP04_omicron_No_AS_IFIK/02_analysis/all_mapped.txt"
# path_time_all_ids <- "/storage/NGS_RnD_analyses/20220404_x1_EXP04_omicron_No_AS_IFIK/02_analysis/all_infos.txt"
# add exp name

myboard <- pins::board_folder("./DORASboard")
LoadDataFromNascard <-
    function(mapped_file_path_list,
             all_infos_file_path_list,
             name_experiment) {
        for (file in 1:length(all_infos_file_path_list)) {
            df <-
                make_df(
                    path_all_mapped = mapped_file_path_list[file],
                    path_time_all_ids = all_infos_file_path_list[file],
                    exp_name = name_experiment
                )
            if (file == 1) {
                df_all <-  df[0]
                
            }
            
            df_all <- rbind(df_all, df)
        }
        
        return(df_all)
    }

MergeRunsByTime <- function(older,newer,sup_expname){
    "Merge two runs by adding up the timepoints this must be done before calculations 
    involving time are done"
    # if ( colnames(older) %in% colnames(newer)){
        # break
    # }
    max_time <- max(older$hours_elapsed)
    cat("max time for older exp is:")
    print(max_time)
    newer$hours_elapsed<- newer$hours_elapsed + max_time
    newdf <-bind_rows(older,newer)
    newdf$sup_expname <- sup_expname
    return(newdf)
}
make_df_no_as <-
    function(path_all_mapped,
             path_time_all_ids,
             exp_name) {
        ## Libraries ####
        library(tidyverse)
        library(data.table)
        library(lubridate)
        library(scales)
        data.table::setDTthreads(threads = 20)
        
        ## loading the  files ####
        
        all_mapped <- fread(path_all_mapped) # nolint
        
        time_all_ids <- fread(path_time_all_ids)
        
        ## Analysis ####
        
        # sum(is.na(time_all_ids))
        # 0
        colnames(time_all_ids) <- c("read_id", "time")
        
        all_mapped <-
            setnames(all_mapped, c("omicron"), c("ref_mapped"))
        # colnames(all_mapped_infos_as)
        
        # Join the infos about the time
        all_mapped_infos_time <-
            all_mapped[time_all_ids, on = .(Read = read_id)]
        
        
        # Remove duplicated reads
        all_mapped_infos_time_no_dups <-
            all_mapped_infos_time[!duplicated(all_mapped_infos_time$Read), ] # no lint
        
        all_mapped_infos_time_no_dups$ref_mapped <-
            factor(
                all_mapped_infos_time_no_dups$ref_mapped,
                levels = c("omicron", "human", "lambda", NA)
            )
        all_mapped_infos_time_no_dups <-
            all_mapped_infos_time_no_dups %>%
            arrange(time)
        # Remove unclassified barcode
        
        # all_mapped_infos_time_no_dups = all_mapped_infos_time_no_dups%>%
        # filter(barcode!="unclassified")
        
        # time as data_time
        all_mapped_infos_time_no_dups$time <-
            as_datetime(all_mapped_infos_time_no_dups$time)
        
        ## replace time unit to hours ####
        # remove NA in time
        all_mapped_infos_time_no_dups <-
            all_mapped_infos_time_no_dups %>%
            filter(!is.na(time)) %>%
            arrange(time)
        
        min_time <- all_mapped_infos_time_no_dups$time[1]
        print(min_time)
        setDT(all_mapped_infos_time_no_dups)
        
        # function to calculate time in hours by substracting min_time to time
        
        all_mapped_infos_time_no_dups <-
            all_mapped_infos_time_no_dups[, hours_elapsed := as.double(time - min_time, unit = "hours")]
        
        all_mapped_infos_time_no_dups <-
            all_mapped_infos_time_no_dups %>%
            filter(!is.na(hours_elapsed))
        
        total_time <-
            max(all_mapped_infos_time_no_dups$hours_elapsed)
        
        # all_mapped_infos_time_no_dups[all_mapped_infos_time_no_dups$hours_elapsed <= total_time, time]
        all_mapped_infos_time_no_dups$exp_name <- exp_name
        total_reads <- length(time_all_ids$time)
        
        # Summary infos about the expirement
        
        cat("Experiment:", exp_name)
        cat("\n Total reads", total_reads, "\n")
        cat("total_time", total_time)
        cat("\n barcodes:",
            unique(all_mapped_infos_time_no_dups$barcode),
            "\n")
        
        
        return(all_mapped_infos_time_no_dups)
    }
make_df <- function(path_all_mapped,
                    path_time_all_ids,
                    exp_name) {
    "This function was create as a one fit all solution for the ASMLST project"
    
    ## Libraries ####
    library(tidyverse)
    library(data.table)
    library(lubridate)
    library(scales)
    data.table::setDTthreads(threads = 20)
    
    ## loading the  files ####
    
    all_mapped <- fread(path_all_mapped) # nolint
    
    time_all_ids <- fread(path_time_all_ids)
    
    ## Analysis ####
    
    colnames(time_all_ids) <- c("read_id", "time", "barcode")
    head(time_all_ids)
    # Join the infos about the time
    all_mapped_infos_time <-
        all_mapped[time_all_ids, on = .(Read = read_id)]
    
    
    # Remove duplicated reads
    all_mapped_infos_time_no_dups <-
        all_mapped_infos_time[!duplicated(all_mapped_infos_time$Read), ] # no lint
    
    all_mapped_infos_time_no_dups$ref_mapped <-
        as.factor(all_mapped_infos_time_no_dups$Ref)
    all_mapped_infos_time_no_dups <-
        all_mapped_infos_time_no_dups %>%
        arrange(time)
    # Remove unclassified barcode
    
    # time as data_time
    all_mapped_infos_time_no_dups$time <-
        as_datetime(all_mapped_infos_time_no_dups$time)
    
    ## replace time unit to hours ####
    # remove NA in time
    all_mapped_infos_time_no_dups <-
        all_mapped_infos_time_no_dups %>%
        filter(!is.na(time)) %>%
        arrange(time)
    
    min_time <- all_mapped_infos_time_no_dups$time[1]
    #print(min_time)
    setDT(all_mapped_infos_time_no_dups)
    
    
    # function to calculate time in hours by substracting min_time to time
    
    all_mapped_infos_time_no_dups <-
        all_mapped_infos_time_no_dups[, hours_elapsed := as.double(time - min_time, unit = "hours")]
    
    all_mapped_infos_time_no_dups <-
        all_mapped_infos_time_no_dups %>%
        filter(!is.na(hours_elapsed)) |>
        filter(!is.na(Ref))
    
    total_time <- max(all_mapped_infos_time_no_dups$hours_elapsed)
    
    # all_mapped_infos_time_no_dups[all_mapped_infos_time_no_dups$hours_elapsed <= total_time, time]
    all_mapped_infos_time_no_dups$exp_name <- exp_name
    total_reads <- length(time_all_ids$time)
    # Summary infos about the expirement
    
    
    
    return(all_mapped_infos_time_no_dups)
}

# path_as_infos <- "/storage/NGS_RnD_analyses/20220630_x1_EXP07_Rec_full_AS_ifik/other_reports/adaptive_sampling_FAT50548_1c423599.csv"
# path_all_mapped <- "/storage/NGS_RnD_analyses/20220630_x1_EXP07_Rec_full_AS_ifik/02_analysis/all_mapped.txt"
# path_time_all_ids <- "/storage/NGS_RnD_analyses/20220630_x1_EXP07_Rec_full_AS_ifik/02_analysis/all_infos.txt"

# match the cols str of each

match_structure <- function(df1, df2) {
    for (i in seq_along(df1)) {
        class(df2[[i]]) <- class(df1[[i]])
    }
    return(df2)
}
make_df_as <- function(path_all_mapped,
                       path_as_infos,
                       path_time_all_ids,
                       exp_name,
                       barcode = FALSE) {
    ## Libraries ####
    library(tidyverse)
    library(data.table)
    library(lubridate)
    
    if (exp_name == "") {
        cat("Don't forget the exp name")
        break
    }
    ## Adaptive sampling infos
    # as_infos<-fread("/storage/NGS_RnD_analyses/20220407_x1_AS_RBC_AS_IFIK/01_data/other_reports/adaptive_sampling_FAT51564_529e37bb.csv")
    as_infos <- fread(path_as_infos)
    
    
    ## Mapping infos of the reads
    # all_mapped<-fread("/storage/NGS_RnD_analyses/20220407_x1_AS_RBC_AS_IFIK/02_analysis/all_mapped.txt")
    all_mapped <- fread(path_all_mapped)
    
    ## Time infos to read the data table
    # time_all_ids <- fread("/storage/NGS_RnD_analyses/20220407_x1_AS_RBC_AS_IFIK/02_analysis/all_infos.txt")
    time_all_ids <- fread(path_time_all_ids)
    # 3rd column doesnt matter....
    str(time_all_ids)
    ## Analysis ####
    
    # remove the 3rd columm
    # write name of the data frame
    if (barcode == FALSE) {
        colnames(time_all_ids) <- c("read_id", "time")
    } else {
        colnames(time_all_ids) <- c("read_id", "time", "barcode")
    }
    
    
    # Certain reads are not passed through the adaptive sampling "decision" filter, for unknown reasons
    
    # joining mapping infos and Adaptive sampling infos
    all_mapped_infos_as <-
        as_infos[all_mapped, on = .(read_id = Read)]
    
    all_mapped_infos_as <-
        setnames(all_mapped_infos_as, c("omicron"), c("ref_mapped"))
    # colnames(all_mapped_infos_as)
    
    # Join the infos about the time
    all_mapped_infos_as_time <-
        all_mapped_infos_as[time_all_ids, on = .(read_id = read_id)]
    
    
    # Check duplicated reads
    # all_mapped_infos_as_time_dups <- all_mapped_infos_as_time[duplicated(all_mapped_infos_as_time$read_id),]
    
    # Remove duplicated reads
    all_mapped_infos_as_time_no_dups <-
        all_mapped_infos_as_time[!duplicated(all_mapped_infos_as_time$read_id), ]
    
    ## Add exp_n and barcode to match the barcoded experiment to build a data base ####
    
    
    ## the name of the exp refers to the unique exp name used for the manuscript
    all_mapped_infos_as_time_no_dups$exp_name <- exp_name
    
    
    
    # Remove unclassified barcode
    # and change the unidentified reads to unkown
    
    all_mapped_infos_as_time_no_dups <-
        all_mapped_infos_as_time_no_dups %>%
        filter(barcode != "unclassified") %>%
        mutate(decision = ifelse(is.na(decision), "unknown", decision))
    
    ## Change the time to hours
    all_mapped_infos_as_time_no_dups$time <-
        ymd_hms(all_mapped_infos_as_time_no_dups$time)
    # (all_mapped_infos_as_time_no_dups$time[1])
    ## Order time
    all_mapped_infos_as_time_no_dups <-
        all_mapped_infos_as_time_no_dups %>% arrange(time)
    
    # We remove NAs from time col
    all_mapped_infos_as_time_no_dups <-
        all_mapped_infos_as_time_no_dups %>% filter(!is.na(time))
    # rm(all_mapped,all_mapped_infos_as,all_mapped_infos_as_time,as_infos,time_all_ids)
    
    
    ## modify the time to hours from date
    library(lubridate)
    # verify total time
    # take first time point (must be ordered first)
    min_time <- (all_mapped_infos_as_time_no_dups$time[1])
    
    total_time <-
        difftime(last(all_mapped_infos_as_time_no_dups$time),
                 min_time,
                 units = "hours")
    
    # Create a new column shows the time differences as hours using data.table
    setDT(all_mapped_infos_as_time_no_dups)
    
    # hours elapsed
    all_mapped_infos_as_time_no_dups[, hours_elapsed := as.double(time - min_time, units = "hours")]
    
    all_mapped_infos_as_time_no_dups <-
        all_mapped_infos_as_time_no_dups %>% arrange(hours_elapsed)
    
    # reorder the groups
    all_mapped_infos_as_time_no_dups$decision <-
        factor(
            all_mapped_infos_as_time_no_dups$decision,
            levels = c("stop_receiving", "unblock", "no_decision", "unknown")
        )
    all_mapped_infos_as_time_no_dups$ref_mapped <-
        factor(
            all_mapped_infos_as_time_no_dups$ref_mapped,
            levels = c("omicron", "human", "lambda", NA)
        )
    
    total_reads <- length(time_all_ids$time)
    # Summary infos about the expirement
    cat("Experiment:", exp_name)
    cat("\n Total reads", total_reads, "\n")
    cat("total_time", total_time)
    
    # as.table(all_mapped_infos_as_time_no_dups %>% group_by(decision, ref_mapped, barcode) %>%
    #     summarise(num_reads = n(), Percentage = (n() / total_reads) * 100))
    return(all_mapped_infos_as_time_no_dups)
}

## get the length of the gene ref

# NC_000913.3:3877705-3880119_gyrB

str = "NC_000913.3:3877705-3880119_gyrB"

gene_size_from_Ref <- function(str) {
    library(stringr)
    'str="NC_000913.3:3877705-3880119_gyrB" -> 2414'
    str1 = str_split_fixed(str, ":", 2)[, 2]
    str2 = str_split_fixed(str1, "_", 2)[, 1]
    start = as.numeric(str_split_fixed(str2, "-", 2)[, 1])
    end = as.numeric(str_split_fixed(str2, "-", 2)[, 2])
    return(end - start)
    
}

## Create summary table for all experiments
make_summary_table <- function(df) {
    # This function takes a df containing the nprct from the fr
    # function add_n_prct()
    
    
    
    ## we add the n percentage and the max coverage for the summary graph and exp number
    if (!length(df$barcode) > 0) {
        df$barcode = "barcode0" ## barcode0 is a fake label for non NBC experiments
    }
    if (!length(df$decision) > 0) {
        df$decision = "Control" ## barcode0 is a fake label for non NBC experiments
    }
    
    summary_table <- df %>%
        # filter(ref_mapped == "omicron")
        # mutate(ref_mapped = ifelse(is.na(ref_mapped), "unmapped", ref_mapped)) %>%
        # mutate(ref_mapped = ifelse(is.na(decision),"unknown",decision))%>%
        group_by(barcode, exp_name, decision) %>%
        summarise(
            num_read = n(),
            mean_read_len = mean(ReadLen),
            sd_read_len = sd(ReadLen),
            # AS = ifelse(decision %in% c("unblock"),"AS","Control"),
            completeness = max(cum_coverage)
        )
    return(summary_table)
}

## reordering the cols with same colnames but different order
matching_df_col <- function(summary_to_match, df_to_be_matched) {
    same_cols <-
        sum(!colnames(df_to_be_matched) %in% colnames(summary_to_match))
    # print(same_cols)
    if (same_cols > 0) {
        notpresentcols <-
            which(!colnames(df_to_be_matched) %in% colnames(summary_to_match))
        # print(notpresentcols)
        cat(("Some cols are missing: \n"),
            colnames(df_to_be_matched)[notpresentcols])
    } else {
        matching <-
            match(colnames(df_to_be_matched),
                  colnames(summary_to_match))
        summary_matched <- summary_to_match[, ..matching]
        same_or_not <-
            identical(colnames(summary_matched),
                      colnames(df_to_be_matched))
        
        cat(paste(
            "Cols are the same now? \n ",
            same_or_not,
            "\n",
            "Finished \n"
        ))
        return(summary_matched)
    }
}

# test_make_df_as <- make_df_as(path_all_mapped = path_all_mapped, path_as_infos = path_as_infos, path_time_all_ids = path_time_all_ids, exp_name = "test")


## Fucntion to create col with the n percent per time point !! Needs ComputeN_prct !! ####
add_n_prct <- function(df_base_cov) {
    setDT(df_base_cov)
    
    total_nprct <- c()
    # n= 0
    t1 <- Sys.time()
    
    system.time(for (i in c(1:length(df_base_cov$hours_elapsed))) {
        current <- df_base_cov[1:i, ]
        # current<-df_base_cov[df_base_cov$hours_elapsed<=tmp_time,]
        total_nprct <- c(total_nprct, ComputeN_prct(current))
    })
    
    ## Improved performance on add_n_prct with dynamic
    # for (i in df_base_cov$base_cov){
    #     new <- i
    #     cum_reads <- c(cum_reads,new)
    #     # keep track of the number of position that reached >=20
    #     # once a poisiton reached 20 then its useless to count it
    
    # }
    
    total_nprct_new <- total_nprct
    
    ## Graph of the coverage of the genome and the mean coverage (X) ####
    
    df_cov_nprct <- df_base_cov %>% mutate(n_prct = total_nprct)
    t2 <- Sys.time()
    cat(t2 - t1)
    return(df_cov_nprct)
}

## Compute the number of bases over time

## Function to compute the depth of each position #################################################################

## helper function to append elements to a list

append_list <- function(my_list, item) {
    len_my_list <- length(my_list)
    
    my_list[len_my_list + 1] <- item
    return(my_list)
    
}

cum_coverage_fct <- function(df, help = FALSE) {
    #    if (help == TRUE | df == NULL) {
    #     print("This function takes a data frame (df) as input and returns the same data frame with
    #'     \n the coverage of the genome. \n Column cum_coverage")
    #'     this function works with me
    
    #    }
    # first timepoint
    t1 <- Sys.time()
    df_cov_nprct <- df %>%
        arrange(hours_elapsed) %>%
        # mutate(total_bases = cumsum(ReadLen)) %>%
        # arrange(hours_elapsed) %>%
        # group_by(Ref) |>
        # filter(ref_mapped == "omicron" & decision == "stop_receiving") %>%
        # mutate(cumsum_read_len = cumsum(ReadLen)) %>%
        # mutate(cumsum_read_aln = cumsum(ReadAln)) %>%
        # mutate(max_cov = max(cumsum_read_len / RefLen)) %>%
        # ungroup() %>%
        ### add the % of coverage ####
    group_by(Read) %>%
        mutate(start_end = list(seq(Pos, EndPos))) %>%
        mutate(base_cov = list(unlist(start_end))) %>%
        
        ungroup() %>%
        arrange(hours_elapsed)
    
    # second timepoint
    t2 <- Sys.time()
    cat("first step:")
    cat(t2 - t1)
    # t2_total = t2_total + t2-t1
    # start <- proc.time()
    
    df_list <- list()
    
    # empty_vector <- length(df_cov_nprct$hours_elapsed)
    empty_vector <- c()
    df_final <-
        data.frame(
            "cum_coverage" = empty_vector,
            "cov_size" = empty_vector ,
            "Ref" = empty_vector,
            "hours_elapsed" = empty_vector,
            "barcode" = empty_vector
        )
    
    # Calculation of the completeness adapted to the reference genome
    #'
    #' update for the ASMLST project
    refs <- unique(df_cov_nprct$Ref)
    barcodes <- unique(df_cov_nprct$barcode)
    
    
    
    for (ref in refs) {
        cum_coverage <- c()
        pct_total <- c()
        ref_len <- df_cov_nprct[df_cov_nprct$Ref == ref,]$RefLen[1]
        print(ref)
        # print(ref_len)
        
        
        #<- data.frame(cum_coverage,cov_size ,Ref, hours_elapsed)
        for (barcode in barcodes) {
            print(barcode)
            base_cov_list <-
                df_cov_nprct |> filter(Ref == ref, barcode == barcode) |> pull(base_cov)
            for (i in base_cov_list) {
                new <- c(i)
                if (sum(new %in% unique(cum_coverage)) == length(new)) {
                    pct_total <- c(pct_total, last(pct_total))
                }
                else{
                    cum_coverage <- c(cum_coverage, new)
                    pct <-
                        (length(unique(cum_coverage)) / ref_len) * 100
                    pct_total <- c(pct_total, pct)
                }
            }
            hours_elapsed_cur <-
                df_cov_nprct |> filter(Ref == ref , barcode == barcode) |> pull(hours_elapsed)
            df_final <-
                bind_rows(
                    df_final,
                    data.frame(
                        cum_coverage = pct_total,
                        cov_size = length(unique(cum_coverage)),
                        Ref = ref,
                        hours_elapsed = hours_elapsed_cur,
                        barcode = barcode
                    )
                )
            print("Df cur is a:")
        }
        print(str(df_final))
        
    }
    t3 <- Sys.time()
    print("second step:")
    print(t3 - t2)
    
    return(df_final)
    
}
# cum_coverage_fct(df_m1)

## Compute the percentage of Ns at each position #####

ComputeN_prct <- function(df) {
    "This function computes the percentage of Ns in o"
    full_coverage <- unlist(df$base_cov)
    depth <- data.table(bases = full_coverage)
    # coverage per bases sequenced from the vector of position covered(counting number of times each position appears)
    depth <- depth[, .N, by = bases]
    n_prct <-
        ((sum(depth$N < 20) + (29872 - length(depth$N))) / 29872) * 100
    # ## compute n%
    return(n_prct)
    # print(n_prct)
}
ComputeN_depth <- function(df) {
    full_coverage <- unlist(df$base_cov)
    depth <- data.table(bases = full_coverage)
    # coverage per bases sequenced from the vector of position covered(counting number of times each position appears)
    depth <- depth[, .N, by = bases]
    return(depth)
}

# Graph functions ####
# ReadLen with counts for as
Read_length_counts_AS_combined <-
    function(df, grouping = "ref_mapped") {
        # data frame contains infos about the number of read length , counts reads and %
        sum_reads <- df %>%
            group_by(exp_name) %>%
            mutate(total_reads = n()) %>%
            ungroup() %>%
            filter(!is.na(ref_mapped)) %>%
            filter(decision != "unknown") %>%
            # filter(decision == "Control" ) %>%
            group_by(decision, ref_mapped) %>%
            summarise(
                total_reads = mean(total_reads),
                labels = paste(n(), "reads", "\n ",
                               round((
                                   n() / total_reads * 100
                               ), 2), "%")
            ) %>%
            filter(ref_mapped == "SARS-CoV-2")
        
        # pivot_wider(names_from = decision, values_from = num_samples)
        print(sum_reads)
        ## Graph
        print(table(df$decision, df$ref_mapped))
        df %>%
            filter(ref_mapped %in% c("SARS-CoV-2", "Human", "Lambda")) %>%
            filter(decision %in% c("Enriched", "Rejected", "No Decision", "Control")) %>%
            ggplot(aes(
                x = as.factor(decision),
                y = ReadLen,
                fill = as.factor(ref_mapped)
            )) +
            geom_boxplot(
                outlier.size = 0.5,
                alpha = 0.5,
                position = position_dodge(preserve = "single", width = 0.8)
            ) +
            geom_text(
                data = sum_reads,
                aes(x = decision, y = 50, label = labels),
                position = position_dodge2(width = .8)
            ) +
            annotate(
                "segment",
                size = 0.5,
                color = "black",
                x = 3.5,
                xend = 3.5,
                y = 50,
                yend = 100000
            ) +
            ylab("Read length (bp)") +
            xlab("") +
            scale_y_continuous(
                limits = c(50, 100000),
                breaks = c(100, 1000, 10000),
                trans = "log10",
                labels = trans_format("log10", math_format(10 ^ .x))
            ) +
            annotation_logticks(sides = "l") +
            theme_classic() +
            ggtitle(paste(df$exp_name)) +
            scale_fill_manual(
                values = c("#f31212b0", "#4bd88f", "#338bffd2"),
                name = "Mapped references",
                labels = c("SARS-CoV-2", "Human", "Lambda")
            ) +
            theme(
                panel.grid.major.y = element_line(
                    color = "black",
                    size = 0.1,
                    linetype = 2
                ),
                strip.text = element_text(size = 16),
                axis.title = element_text(size = 18),
                legend.text = element_text(size = 14),
                legend.title = element_text(size = 14),
                axis.ticks.x = element_line(size = 0),
                axis.text = element_text(size = 14)
            )
        # facet_grid(.~as.factor(decision),space = "fixed", scales = "fixed")
    }

Read_length_counts_AS <- function(df, grouping = "ref_mapped") {
    df$ref_mapped <- factor(
        x = df$ref_mapped,
        levels = c("omicron", "human", "lambda"),
        labels = c("SARS-CoV-2", "Human", "Lambda")
    )
    df$decision <- factor(
        x = df$decision,
        levels = c("stop_receiving", "unblock", "no_decision"),
        labels = c("Enriched", "Rejected", "No Decision")
    )
    
    sum_reads <- df %>%
        # group_by(exp_name) %>%
        mutate(total_reads = n()) %>%
        ungroup() %>%
        filter(!is.na(ref_mapped)) %>%
        filter(decision != "unknown") %>%
        # filter(decision == "Control" ) %>%
        group_by(decision, ref_mapped) %>%
        summarise(
            total_reads = mean(total_reads),
            labels = paste(n(), "reads", "\n ",
                           round((
                               n() / total_reads * 100
                           ), 2), "%")
        ) %>%
        filter(ref_mapped == "SARS-CoV-2") # TODO change the labelling
    print(sum_reads)
    
    df %>%
        filter(ref_mapped %in% c("SARS-CoV-2", "Human", "Lambda")) %>%
        filter(decision %in% c("Enriched", "Rejected", "No Decision")) %>%
        group_by(ref_mapped) %>%
        # mutate(ref_mapped = ifelse(is.na(ref_mapped), "unmapped", ref_mapped)) %>%
        # filter(decision != "unknown") %>%
        ggplot(aes(x = decision, y = ReadLen, fill = ref_mapped)) +
        geom_boxplot(
            outlier.size = 0.5,
            alpha = 0.5,
            position = position_dodge(preserve = "single", width = 0.8)
        ) +
        geom_text(
            data = sum_reads,
            aes(x = decision, y = 50, label = labels),
            position = position_dodge2(width = .8)
        ) +
        
        # annotate(
        #     geom = "text", x = "stop_receiving",
        #     label = paste(
        #         sum_reads$stop_receiving, "reads", "\n ",
        #         round((sum_reads$stop_receiving / length(df$ReadLen) * 100), 2), "%"
        #     ),
        #     y = min((df$ReadLen), na.rm = TRUE)
        # ) +
        # annotate(
        #     geom = "text", x = "unblock",
    #     label = paste(
    #         sum_reads$unblock, "reads", "\n ",
    #         round((sum_reads$unblock / length(df$ReadLen) * 100), 2), "%"
    #     ),
    #     y = min((df$ReadLen), na.rm = TRUE)
    # ) +
    # annotate(
    #     geom = "text", x = "no_decision",
    #     label = paste(
    #         sum_reads$no_decision, "reads", "\n ",
    #         (round((sum_reads$no_decision / length(df$ReadLen) * 100), 2)), "%"
    #     ),
    #     y = min((df$ReadLen), na.rm = TRUE)
    # ) +
    ylab("Read length (bp)") +
        xlab("") +
        scale_y_continuous(
            limits = c(50, 100000),
            breaks = c(100, 1000, 10000),
            trans = "log10",
            labels = trans_format("log10", math_format(10 ^ .x))
        ) +
        theme_classic() +
        ggtitle(paste(df$exp_name)) +
        scale_fill_manual(
            values = c("#f31212b0", "#4bd88f", "#338bffd2"),
            name = "Mapped references",
            labels = c("SARS-CoV-2", "Human", "Lambda")
        ) +
        theme(
            panel.grid.major.y = element_line(
                color = "black",
                size = 0.1,
                linetype = 2
            ),
            strip.text = element_text(size = 16),
            axis.title = element_text(size = 18),
            legend.text = element_text(size = 14),
            legend.title = element_text(size = 14),
            axis.ticks.x = element_line(size = 0),
            axis.text.x = element_text(size = 0)
        )
    # facet_grid(.~as.factor(decision),space = "fixed", scales = "fixed")
}

# Read length for as bc
Read_length_counts_AS_bc <- function(df, grouping = "ref_mapped") {
    sum_reads <- df %>%
        filter(!is.na(ref_mapped)) %>%
        group_by(decision, barcode) %>%
        summarise(count = n()) %>%
        select(-c(decision))
    # pivot_wider(names_from = decision, values_from = num_samples)
    
    
    df %>%
        filter(!is.na(ref_mapped)) %>%
        group_by(ref_mapped) %>%
        # mutate(num_samples = n()) %>%
        mutate(ref_mapped = ifelse(is.na(ref_mapped), "unmapped", ref_mapped)) %>%
        filter(decision != "unknown") %>%
        ggplot(aes(x = decision, y = ReadLen, fill = ref_mapped)) +
        geom_boxplot(outlier.size = 0.5) +
        geom_label(data = sum_reads, aes(
            y = (max(df$ReadLen)),
            x = decision,
            label = count
        )) +
        # annotate(
        #     geom = "label", x = "stop_receiving",
        #     label = paste(sum_reads$stop_receiving, "reads"),
        #     y = max((df$ReadLen), na.rm = TRUE)
        # ) +
        # annotate(
        #     geom = "label", x = "unblock",
        #     label = paste(sum_reads$unblock, "reads"),
        #     y = max((df$ReadLen), na.rm = TRUE)
        # ) +
        # annotate(
    #     geom = "label", x = "no_decision",
    #     label = paste(sum_reads$no_decision, "reads"),
    #     y = max((df$ReadLen), na.rm = TRUE)
    # ) +
    scale_y_continuous(
        limits = c(50, 100000),
        breaks = c(100, 1000, 10000),
        trans = "log10",
        labels = trans_format("log10", math_format(10 ^ .x))
    ) +
        scale_fill_manual(
            values = c("#4bd88f", "#338bffd2", "#f31212b0", "#b6b5b5"),
            name = "Mapped references",
            labels = c("Human", "Lambda", "SARS-CoV-2")
        ) +
        theme_classic() +
        ggtitle(paste(paste(df$exp_name))) +
        theme(
            strip.text = element_text(size = 16),
            axis.title = element_text(size = 18),
            legend.text = element_text(size = 14),
            legend.title = element_text(size = 14),
            axis.text.x = element_text(
                angle = 45,
                hjust = 1,
                size = 14
            )
        )
}

# Read_length_counts(test_make_df_as)
## ReadLen for non as
Read_length_counts_noAS <- function(df, grouping = "ref_mapped") {
    sum_reads <- df %>%
        filter(!is.na(ref_mapped)) %>%
        group_by(ref_mapped) %>%
        summarise(num_samples = n()) %>%
        pivot_wider(names_from = ref_mapped, values_from = num_samples)
    
    
    df %>%
        filter(!is.na(ref_mapped)) %>%
        group_by(ref_mapped) %>%
        ggplot(aes(
            x = (ref_mapped),
            y = ReadLen,
            fill = ref_mapped
        )) +
        geom_boxplot(
            outlier.size = 0.5,
            alpha = 0.5,
            position = position_dodge(preserve = "single")
        ) +
        annotate(
            geom = "text",
            x = "human",
            label = paste(sum_reads$human, "reads", "\n ",
                          (round((sum_reads$human / length(df$Read) * 100), 2
                          )), "%"),
            y = min((df$ReadLen) - 50, na.rm = TRUE)
        ) +
        annotate(
            geom = "text",
            x = "omicron",
            label = paste(sum_reads$omicron, "reads", "\n ",
                          (round((sum_reads$omicron / length(df$Read) * 100), 2
                          )), "%"),
            y = min((df$ReadLen) - 50, na.rm = TRUE)
        ) +
        annotate(
            geom = "text",
            x = "lambda",
            label = paste(sum_reads$lambda, "reads", "\n ",
                          (round((sum_reads$lambda / length(df$Read) * 100), 2
                          )), "%"),
            y = min((df$ReadLen) - 50, na.rm = TRUE)
        ) +
        scale_y_continuous(
            limits = c(50, 100000),
            breaks = c(100, 1000, 10000),
            trans = "log10",
            labels = trans_format("log10", math_format(10 ^ .x))
        ) +
        scale_fill_manual(
            values = c("#f31212b0", "#4bd88f", "#338bffd2"),
            name = "Mapped references",
            labels = c("SARS-CoV-2", "Human", "Lambda")
        ) +
        ylab("Read Length (bp)") +
        xlab("") +
        theme_classic() +
        ggtitle(paste(df$exp_name), subtitle = "No Adaptive sampling") +
        theme(
            panel.grid.major = element_line(
                color = "black",
                size = 0.1,
                linetype = 2
            ),
            strip.text = element_text(size = 16),
            axis.line.y = element_line(size = 0),
            axis.title = element_text(size = 0),
            legend.text = element_text(size = 14),
            legend.title = element_text(size = 14),
            axis.text.x = element_text(
                angle = 45,
                hjust = 1,
                size = 0
            )
        )
}

# Coverage and quality plots
Coverage_plot <- function(df_cov_nprct) {
    # plus_ninety <- min(df_cov_nprct[df_cov_nprct$cum_coverage > 99, ]$hours_elapsed)
    df_cov_nprct %>%
        ggplot(aes(x = hours_elapsed, y = (cumsum_read_len / 29872))) +
        geom_line(size = 1.5, color = "black") +
        # max coverage
        geom_hline(aes(yintercept = max_cov)) +
        geom_line(aes(x = hours_elapsed, y = (100 - n_prct)),
                  color = "#8cc276",
                  size = 1.5) +
        # annotate("segment",
        #     x = plus_ninety, xend = plus_ninety,
        #     yend = 0, y = -4,
        #     arrow = arrow(type = "closed"), size = 0, color = "#b95959"
        # ) +
        
        # geom_hline(aes(yintercept = 1), color = "red", linetype = "dotted", ) +
        
        xlab("Time (hours)") +
        ylab("Mean Coverage (X)") +
        
        # read aligned
        ggtitle("Coverage over time and quality",
                subtitle = paste(df_cov_nprct$exp_name)) +
        scale_y_continuous(
            breaks = seq(0, 110, 10),
            sec.axis = sec_axis(~ . * 1,
                                name = "Quality (%)",
                                breaks = seq(0, 100, 10))
        ) +
        scale_x_continuous(breaks = seq(0, max(df_cov_nprct$hours_elapsed), 5)) +
        scale_color_manual(values = c(
            # "Percentage of Ref coverage(%)" = "#7676c2",
            "Mean Coverage(X)" = "black",
            "Quality (%)" = "#8cc276"
        )) +
        theme_classic() +
        theme(
            panel.grid.major = element_line(
                color = "black",
                size = 0.1,
                linetype = 2
            ),
            axis.text = element_text(size = 12),
            axis.line.y = element_line(size = 0.5),
            axis.title = element_text(size = 14),
            legend.text = element_text(size = 12),
            legend.position = "bottom",
            legend.title = element_text(size = 16)
        )
}

quality_plot <- function(df_cov_nprct) {
    print(max(df_cov_nprct$cum_coverage))
    plus_ninety <- df_cov_nprct %>%
        group_by(exp_name) %>%
        filter(cum_coverage > 99) %>%
        summarise(cov_99_time = min(hours_elapsed)) %>%
        pivot_wider(names_from = exp_name, values_from = cov_99_time)
    
    head(plus_ninety)
    
    colnames(plus_ninety) <- c("AS", "noAS")
    
    df_cov_nprct <- df_cov_nprct %>%
        group_by(exp_name) %>%
        mutate(max_exp_name = max(hours_elapsed)) %>%
        ungroup()
    df_cov_nprct %>%
        ggplot() +
        geom_line(aes(
            x = hours_elapsed,
            y = (100 - n_prct),
            color = exp_name
        ), size = 1.5) +
        # time of > 99% of as
        annotate(
            "segment",
            x = plus_ninety$AS,
            xend = plus_ninety$AS,
            yend = 0,
            y = -4,
            arrow = arrow(type = "closed"),
            size = 0,
            color = "#b95959"
        ) +
        # time of > 99% of no as
        annotate(
            "segment",
            x = plus_ninety$noAS,
            xend = plus_ninety$noAS,
            yend = 0,
            y = -4,
            arrow = arrow(type = "closed"),
            size = 0,
            color = "#2cb66a"
        ) +
        xlab("Time (hours)") +
        ylab("Quality (%)") +
        
        # read aligned
        ggtitle("Quality",
                subtitle = paste(df_cov_nprct$exp_name)) +
        scale_y_continuous(breaks = seq(0, 110, 10), ) +
        scale_x_continuous(breaks = seq(0, max(df_cov_nprct$hours_elapsed), 5),
                           limits = c(0, min(df_cov_nprct$max_exp_name))) +
        scale_color_manual(
            "",
            values = c("#b95959", "#2cb66a"),
            labels = c("Adaptive sampling",
                       "No Adaptive sampling")
        ) +
        theme_classic() +
        theme(
            panel.grid.major = element_line(
                color = "black",
                size = 0.1,
                linetype = 2
            ),
            axis.text = element_text(size = 12),
            axis.line.y = element_line(size = 0.5),
            axis.title = element_text(size = 14),
            legend.text = element_text(size = 12),
            legend.position = "bottom",
            legend.title = element_text(size = 16)
        )
}

mean_cov_plot <- function(df_cov_nprct) {
    plus_ninety <-
        min(df_cov_nprct[df_cov_nprct$cum_coverage > 99, ]$hours_elapsed) # TODO adapt the fct to adapt to the cum coverage
    
    df_cov_nprct <- df_cov_nprct %>%
        group_by(exp_name) %>%
        mutate(max_exp_name = max(hours_elapsed)) %>%
        ungroup()
    df_cov_nprct %>%
        ggplot(aes(x = hours_elapsed,
                   y = (cumsum_read_len / 29872))) +
        geom_line(size = 1.5, aes(color = exp_name)) +
        # max coverage
        # geom_hline(aes(yintercept = max_cov)) +
        # geom_line(aes(x = hours_elapsed, y = (100 - n_prct)),
        #     color = "#8cc276", size = 1.5
        # ) +
        # annotate("segment",
        #     x = plus_ninety, xend = plus_ninety,
        #     yend = 0, y = -4,
        #     arrow = arrow(type = "closed"), size = 0, color = "#b95959"
        # ) +
        
    # geom_hline(aes(yintercept = 1), color = "red", linetype = "dotted", ) +
    
    xlab("Time (hours)") +
        ylab("Mean Coverage (X)") +
        
        # read aligned
        ggtitle("Comparison of coverage of AS vs no AS",
                subtitle = paste(df_cov_nprct$exp_name)) +
        scale_y_continuous(breaks = seq(0, 110, 10)) +
        scale_x_continuous(breaks = seq(0, max(df_cov_nprct$hours_elapsed), 5),
                           limits = c(0, min(df_cov_nprct$max_exp_name))) +
        scale_color_manual(
            "",
            values = c("#b95959", "#2cb66a"),
            labels = c("Adaptive sampling",
                       "No Adaptive sampling")
        ) +
        theme_classic() +
        theme(
            panel.grid.major = element_line(
                color = "black",
                size = 0.1,
                linetype = 2
            ),
            axis.text = element_text(size = 12),
            axis.line.y = element_line(size = 0.5),
            axis.title = element_text(size = 14),
            legend.text = element_text(size = 12),
            legend.position = "bottom",
            legend.title = element_text(size = 16)
        )
}
## function to compute the time needed to reach a specific coverage


create_time_to_coverage_function <- function(mean_cov_thresholds,
                                             exp_name_filter = NULL,
                                             exp_name_labels = NULL) {
    return(function(exp_data) {
        # Validate exp_name_labels if provided
        unique_exp_names <- if (!is.null(exp_name_filter)) {
            unique(exp_data[exp_name_filter %in% unique(exp_data$exp_name)]$exp_name)
        } else {
            unique(exp_data$exp_name)
        }
        
        if (!is.null(exp_name_labels) &&
            length(unique_exp_names) != length(exp_name_labels)) {
            stop("The number of labels must correspond to the unique exp_name values.")
        }
        
        # Set default labels if none provided
        if (is.null(exp_name_labels)) {
            exp_name_labels <- unique_exp_names
        }
        
        exp_data %>%
            ungroup() %>%
            mutate(exp_name = factor(exp_name,
                                     levels = unique_exp_names,
                                     labels = exp_name_labels)) %>%
            # Corrected filter statement
            {
                if (!is.null(exp_name_filter)) {
                    . %>% filter(across(all_of(exp_name_filter)))
                } else {
                    .
                }
            } %>%
            mutate(mean_cov = cumsum_read_aln / RefLen) %>%
            group_by(barcode, exp_name) %>%
            do({
                times <- data.frame()
                
                for (threshold in mean_cov_thresholds) {
                    time_to_x_var <- paste0("time_to_", threshold)
                    times[[time_to_x_var]] <-
                        min(hours_elapsed[mean_cov >= threshold], na.rm = TRUE)
                }
                
                data.frame(barcode, exp_name, times) %>%
                    pivot_longer(
                        cols = everything(),
                        names_to = "time_to_x",
                        values_to = "time_to_x_val"
                    ) %>%
                    mutate(time_to_x = factor(
                        time_to_x,
                        levels = paste0("time_to_", mean_cov_thresholds),
                        labels = paste0(mean_cov_thresholds, "x")
                    ))
            }) %>%
            ungroup() %>%
            filter(min(ref_bc) == max(ref_bc), .by = time_to_x)
    })
}

# Example usage
# mean_cov_values <- c(1, 2, 3, 20, 30, 40)
# exp_name_filter <- "Enriched MLST (AS)"
# exp_name_labels <- c("WGS", "MLST AS", "AS Nodec", "GWS Opt Ref", "A Longest")
#
# time_to_coverage_func <- create_time_to_coverage_function(mean_cov_values, exp_name_filter, exp_name_labels)
#
# result <- time_to_coverage_func(exp_12_14)
# Example usage
# Function to calculate the mean coverage c(11,12.3,30.2) -> c(10,10,30)
round_to_nearest_10 <- function(x) {
    x[x < 10] <- floor(x[x < 10])
    
    
    x[x >= 10] <- (10 * floor((x[x >= 10]) / 10))
    return(x)
    # return(10 * floor((x + 5) / 10))
}
## ASMLST plots
## Transform a df contains the mean cov col to time to x
CovToTimetoX <- function(df_cov) {
    if (c("mean_cov") %in% colnames(df_cov)) {
        df_time_to_x <- df_cov |>
            mutate(
                time_to_x = as_factor(paste0(as.character(floor(mean_cov)), "X")),
                .by = c(exp_name, barcode, Ref)
            ) |>
            mutate(
                time_to_x_val = min(hours_elapsed),
                .by = c(exp_name, barcode, Ref, time_to_x)
            ) |>
            mutate(
                time_to_x_val = time_to_x_val,
                ref_bc = length(unique(as.character(Ref))),
                .by = c(exp_name, barcode, time_to_x)
            ) |>
            mutate(bc_count = length(unique(as.character(barcode))),
                   .by = c(exp_name, time_to_x))
        return(df_time_to_x)
    }
    # mutate(time_to_x = paste0(as.character(round_to_nearest_10(mean_cov)),"X")) |>
    else{
        errorCondition("No mean_cov column")
    }
}

## plot time to x with a point representing the time when all barcodes are complete and teh mean of all barcodes per experiment
timeline_to_x_plot <-
    function(time_to_x_df,
             size_text = 9,
             x_values = c("20X", "30X", "50X", "100X"),
             exp = NULL,
             colors_exp,
             show_df=FALSE) {
        if (is_null(exp)) {
            exp = unique(time_to_x_df$exp_name)
        }
        # print(colnames(time_to_x_df))
        label_size = (size_text - 1.5) * 0.36
        
        
        base_colors = c("WGS" = wgs_color, "Enriched MLST (AS)" = as_color)
        additional_colors = c("#FFC107", "#1E88E5", "#004D40")
        print(exp)
        if ( sum(c("WGS","Enriched MLST (AS)")%in% exp) == 2) {
            print
        if (length(exp) > 2) {
            mask_colors = !exp %in% c("WGS", "Enriched MLST (AS)")
            additional_factors = exp[mask_colors]
            if (length(additional_factors) > 5) {
                warnings("Too many factors")
            }
            new_colors <- additional_colors[mask_colors]
            names(new_colors) <-  additional_factors
            
            colors <- c(base_colors, new_colors)
        }
        else {
            colors <- base_colors
        }
        }
        else {
            names(additional_colors) <- exp
            colors <- additional_colors[1:length(exp)]
        }
        
        if (length(colors_exp)>0){
            # option to choose the colors of all the exp name manually
            colors = colors_exp
        }
        
        # unique_refs = max(time_to_x_df$ref_bc)
        unique_refs <- length(unique(time_to_x_df$Ref))
        print(unique(time_to_x_df$Ref))
        print(unique_refs)
        
        unique_bc = length(unique(time_to_x_df$barcode))
        print(unique_bc)
        print(colors)            
        
        time_to_x_df_summary <-time_to_x_df |> 
            filter(
                # ref_bc == unique_refs,
                time_to_x %in% x_values,
                bc_count == unique_bc,
                 ref_bc == unique_refs
            ) |>
            mutate(time_to_x = factor(time_to_x, levels = (x_values))) |> 
            reframe(time_complete_per_bc=max(time_to_x_val),time_to_x_val=time_to_x_val,.by =c(time_to_x,exp_name,barcode)) |>
            reframe(
                                       time_complete = max(time_to_x_val),
                                       time_complete_per_bc=time_complete_per_bc,
                                       mean_time_to_x = mean(time_to_x_val),
                                       barcode=barcode,
                                       .by = c(time_to_x, exp_name)
                                   )
        if (show_df == TRUE){
            View(time_to_x_df_summary)
        }
    time_to_x_points <- time_to_x_df_summary |> 
            ungroup() |> 
            distinct(time_complete, mean_time_to_x, time_to_x, exp_name,time_complete_per_bc,barcode)
        time_line_plot <-
            ggplot() +
         # --- Text Layer (Uses the clean summary data, prints ONCE) ---
            geom_text(data = time_to_x_points,
                      aes(x = time_complete, y = time_to_x, fill = exp_name, label = round(time_complete, 1)),
                      size = label_size,
                      nudge_y = 0.5, check_overlap = TRUE) +
            # --- Triangle Point Layer (Uses clean summary data, prints ONCE) ---
            geom_point(data = time_to_x_points,
                       aes(x = time_complete, y = time_to_x, fill = exp_name),
                       size = 3,
                       shape = 25,
                       position = position_nudge(y = 0.2)) +            

            # --- Jitter Layer (The ONLY layer allowed to see the barcode duplicates) ---
            geom_jitter(data = time_to_x_points,
                        aes(x = time_complete_per_bc, y = time_to_x, fill = exp_name),
                        size = 1, alpha = 0.5, shape = 22,
                        position = position_jitterdodge(dodge.width = 0.5, jitter.width = 0),
                        show.legend = FALSE) +
              # --- Mean Target Circle Layer (Uses clean summary data, prints ONCE) ---
            geom_point(data = time_to_x_points,
                aes(x = mean_time_to_x, y = time_to_x, fill = exp_name),
                shape = 21,
                size = 3,
                color = "black"
            ) +
            
            # --- Scales & Custom Designs (Keep these unchanged) ---
            scale_fill_manual(values = colors) +
            xlab("Time (hours)") +
            ylab("Mean Coverage (X)") +
            guides(fill = guide_legend(title = "", override.aes = list(shape = c(25)))) +
            scale_x_continuous(minor_breaks =  seq(0, 100, 5), breaks = seq(0, 100, 10)) +
            theme_pubclean(base_size = text_size) +
            theme(
                axis.ticks = element_blank(),
                panel.grid.minor.x = element_line(color = "black", linewidth = 0.1, linetype = "dashed"),
                panel.grid.major.x = element_line(linewidth = 0.2, color = "black", linetype = "dashed"),
                panel.grid.major.y = element_line(lineend = "round", linewidth = 1, linetype = "solid", color = "black")
            )
        time_line_plot$data <- time_to_x_points
        return(time_line_plot)
    }



