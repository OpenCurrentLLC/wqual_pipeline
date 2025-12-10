library(googledrive) #needed at all?
library(sf)

drive_auth()
reticulate::use_condaenv(condaenv = file.path(getwd(), "env"))

source("_targets.R")

#### A (compile sites) ####

tar_source(files = "a_compile_sites/src/")

tar_make("a_check_dir_structure", callr_function = NULL)
# tar_make("a_fips_descriptions", callr_function = NULL)
# tar_make("a_WQP_site_metadata", callr_function = NULL)
# wqp_d <- tar_read(a_WQP_site_metadata)
# tar_make("a_NWIS_site_metadata", callr_function = NULL)
# nwis_d <- tar_read(a_NWIS_site_metadata)
# tar_make("a_harmonized_WQP_sites", callr_function = NULL)
# tar_make("a_harmonized_NWIS_sites", callr_function = NULL)
# nwis_d2 <- tar_read(a_harmonized_NWIS_sites)
# tar_make("a_AquaMatch_chla_drive_ids", callr_function = NULL)
# d1 <- tar_read(a_AquaMatch_chla_drive_ids)
# tar_make("a_AquaMatch_doc_drive_ids", callr_function = NULL)
# tar_make("a_AquaMatch_sdd_drive_ids", callr_function = NULL)
# tar_make("a_AquaMatch_tss_drive_ids", callr_function = NULL)

# tar_make("a_AquaMatch_chla_sites", callr_function = NULL)
# d2 <- tar_read(a_AquaMatch_chla_sites)
# tar_make("a_AquaMatch_doc_sites", callr_function = NULL)
# tar_make("a_AquaMatch_sdd_sites", callr_function = NULL)
# tar_make("a_AquaMatch_tss_sites", callr_function = NULL)

tar_make("a_AquaMatch_sites", callr_function = NULL)
# d3 <- tar_read(a_AquaMatch_sites)
# zz = filter(d3, MonitoringLocationTypeName == 'River/Stream Perennial')
# zz = filter(d3, MonitoringLocationTypeName == 'River/Stream')
# saveRDS(zz, '~/git/opencurrent/pipeline/scratch/aquamatch_temp/a_AquaMatch_sites.rds')
# d4 <- filter(zz, loc_id == '21PA_WQX-WQN0231')

tar_make("a_all_site_locations", callr_function = NULL)
d4 <- tar_read(a_all_site_locations)
# tar_make("a_save_all_site_locs_drive", callr_function = NULL)
tar_make("a_save_all_site_locs_local", callr_function = NULL)
# tar_make("a_all_site_locs_Drive_id", callr_function = NULL)

tar_make("a_grouped_sites", callr_function = NULL)
d5 <- tar_read(a_grouped_sites)
write_csv(d5, '~/git/opencurrent/pipeline/scratch/aquamatch_temp/a_grouped_sites.csv')
tar_make("", callr_function = NULL)
tar_make("", callr_function = NULL)
tar_make("", callr_function = NULL)
tar_make("", callr_function = NULL)


#### B () ####

# tar_make("b_check_dir_structure", callr_function = NULL)
tar_make("b_config_file_poi", callr_function = NULL)
tar_make("b_yml_poi", callr_function = NULL)
# tar_make("b_check_Drive_parent_folder", callr_function = NULL)
tar_make("b_check_Drive_GEE_folder", callr_function = NULL)
tar_make("b_check_Drive_GEE_folder", callr_function = NULL, use_crew = FALSE, as_job = FALSE)
tar_make("b_ref_locations_poi", callr_function = NULL)
tar_make("b_WRS_pathrow_poi", callr_function = NULL)
tar_make("b_poi_locs_filtered", callr_function = NULL)
tar_make("b_eeRun_script", callr_function = NULL)
tar_make("b_ee_complete_scrip3t", callr_function = NULL)
tar_make("b_ee_fail_script", callr_function = NULL)
tar_make("b_eeRun_poi", callr_function = NULL)
tar_make("b_poi_tasks_complete", callr_function = NULL)
tar_make("b_check_for_failed_tasks", callr_function = NULL)
tar_make("b_send_yml_to_drive", callr_function = NULL)
tar_make("b_save_yml_Drive_info", callr_function = NULL)
tar_make("", callr_function = NULL)
tar_make("", callr_function = NULL)

#debug tools
# tar_make("b_check_Drive_GEE_folder", callr_function = NULL, use_crew = FALSE, as_job = FALSE)
# tar_invalidate("b_check_Drive_GEE_folder")
