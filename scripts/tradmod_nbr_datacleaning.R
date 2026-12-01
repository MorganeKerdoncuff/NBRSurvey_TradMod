##
#### DESCRIPTION ####
##
## Purpose: Cleaning script for data paper "Grazing-dependent communities in the fjord region - data from an observational study in the Nordhordland UNESCO Biosphere Reserve"
## Author: Morgane KERDONCUFF
## ORCID: 0000-0003-2223-1857
## github
## Date created: 11/2022
## Last time modified: 04/2026
## Project: TradMod
## Funding: Norges forskningsråd (NFR)
## Institution: University of Bergen, Norway
##
##

#### PACKAGES ####

library(osfr) # Retrieve raw data from OSF
library(tidyverse) # R language
library(janitor) # Data cleaning
library(readxl) # Read xl files
library(lubridate) # Standard date
library(purrr) # Merge tables
library(terra) # geo coordinates

#### RAW DATA ####

# 1 m^2^ dung collection in non-destructive subplot
dung_raw <- read_excel(path = "data/rawdata/NBR_RawAll.xlsx", sheet="Poo", na="NA")

#### CLEAN DATA OSF UPLOAD ####

## Access to OSF project
nbr_project <- osf_retrieve_node("https://osf.io/5gh3c")
nbr_project
## Define target directory for uploading clean data
target_dir <- osf_ls_files(nbr_project, path = "tradmod_nbr_data", pattern = "cleandata")

#### SITE DESCRIPTION ####

# Raw datasets
## General information about grazing fields selected as study sites
site_raw <- read_excel(path = "data/rawdata/tradmod_nbr_rawsitedescription.xlsx")
## Management data on each study site collected during farmer interviews
management_raw <- read_excel(path = "data/rawdata/CONFIDENTIAL_tradmod_nbr_rawmanagement.xlsx", sheet="Farms Information_R")

# Desired variables
## siteID - Site identification code
## samplingYear - Year of data collection (values: 2019; 2020)
## landscapeZone - Landscape zone (values: coastal; fjord; mountain) adapted from Uttakleiv, Lars A., and Trond Simensen. 2011. “Landskapskartlegging i Norge [Landscape Mapping in Norway].” Plan 43 (3-4): 76–83. https://doi.org/10.18261/ISSN1504-3045-2011-03-04-15.
## municipality - Local administrative region
## latitude25832 - Latitude in coordinate reference system ETRS89 / UTM zone 32N (EPSG 25832)
## longitude25832 - Longitude in coordinate reference system ETRS89 / UTM zone 32N (EPSG 25832)
## habitatType - Simplified habitat type according to shrub dominance, geographical location and land use (values: coastal heathland; permanent grassland; transition heathland; subalpine heathland)
## fieldType - Land use type according to traditional Norwegian farming system (values: infield; outfield)
## livestockType - Type of livestock grazing on site (values: cattle; goat; sheep)
## numberAnimalsAdult - Number of adult animals grazing on site during the year of sampling
## numberAnimalsYoung - Number of young animals grazing on site during the year of sampling (born in the year for sheep & goats, less than 1 year old for cattle)
## fieldAreaHa - Surface area of the site selected for the survey in hectares
## farmGrazingAreaHa - Total surface area of grazing fields (innmark) of the farm, collected from https://gardskart.nibio.no/search (only valid for fieldType = infield)

# Variable names

## R-friendly with janitor package
site_raw <- site_raw |>  
  clean_names("lower_camel")
management_raw <- management_raw |>  
  clean_names("lower_camel")

## Consistent & FAIR
names(site_raw) <- gsub("siteId", "siteID", names(site_raw))
names(site_raw) <- gsub("niBioEcologicalZone", "landscapeZone", names(site_raw))
names(site_raw) <- gsub("year", "samplingYear", names(site_raw))
names(site_raw) <- gsub("epsg25832X", "latitude25832", names(site_raw))
names(site_raw) <- gsub("epsg25832Y", "longitude25832", names(site_raw))
names(site_raw) <- gsub("habitat", "habitatType", names(site_raw))
names(management_raw) <- gsub("siteCode", "siteID", names(management_raw))
names(management_raw) <- gsub("infieldOutfield", "fieldType", names(management_raw))
names(management_raw) <- gsub("typeOfLivestock1", "livestockType", names(management_raw))
names(management_raw) <- gsub("numberOfAnimals1Adults", "numberAnimalsAdult", names(management_raw))
names(management_raw) <- gsub("numberOfAnimals1Young", "numberAnimalsYoung", names(management_raw))
names(management_raw) <- gsub("surveySiteGrazingSurfaceHa", "fieldAreaHa", names(management_raw))
names(management_raw) <- gsub("inmarksbeiteGardskart", "farmGrazingAreaHa", names(management_raw))

# Dataset

## Binding desirable variables
site_description <- left_join(
  subset(site_raw, 
         select = c(siteID, landscapeZone, samplingYear, municipality, latitude25832, longitude25832, habitatType)),
  subset(management_raw,
         select = c(siteID, fieldType, livestockType, numberAnimalsAdult, numberAnimalsYoung, fieldAreaHa, farmGrazingAreaHa))
)

# Variable format

## Variable types (num/chr)
# str(site_description) #validated
## Duplicate check for siteID and geolocation
# get_dupes(site_description, siteID, latitude25832, longitude25832) #validated

# Geographical coordinates

## Conversion to WGS84
### selection coordinates
wsg84 <- subset(site_description, select = c(latitude25832, longitude25832))
names(wsg84) <- gsub("latitude25832", "x", names(wsg84))
names(wsg84) <- gsub("longitude25832", "y", names(wsg84))
### terra requires matrix format
wsg84 <- as.matrix(wsg84)
wsg84 <- wsg84 |> 
  project("epsg:25832", "epsg:4326")

## Round to 2 digits to preserve farmer anonymity
wsg84 <- as.data.frame(wsg84)
wsg84 <- wsg84 |> 
  round(digits = 2)

## Merge with base dataset
site_description <- cbind(site_description, wsg84)
names(site_description) <- gsub("V1", "latitude4326", names(site_description))
names(site_description) <- gsub("V2", "longitude4326", names(site_description))

## Remove coordinates EPSG:25832
site_description <- subset(site_description, select = -c(latitude25832, longitude25832))

## Column rearrange
site_description <- site_description |> 
  relocate(latitude4326, .after = municipality) |> 
  relocate(longitude4326, .after = latitude4326)

# Character variables - desirable categories, NAs, misprints

### Consistent lower camel
site_description <- site_description %>%
  mutate_if(is.character, tolower)

### Category validation
# table(site_description$landscapeZone) #validated
# unique(site_description$municipality) # NA
site_description[is.na(site_description$municipality),] # NA identified - US2 located in Masfjorden
site_description <- site_description |> 
  mutate(municipality = ifelse(siteID == "us2", "masfjorden", municipality))
# table(site_description$habitatType) # five categories instead of four, bog to be removed
site_description <- filter(site_description, habitatType != "bog")
site_description <- site_description |> 
  mutate(habitatType = dplyr::recode(habitatType, "forest clearing" = "transition heathland"))
# table(site_description$fieldType) #validated
# table(site_description$livestockType) # four categories instead of three
site_description <- site_description %>% 
  mutate(livestockType = dplyr::recode(livestockType, "villsau" = "sheep")) %>% 
  mutate(livestockType = dplyr::recode(livestockType, "cow" = "cattle"))

### NA check
# colnames(site_description)[apply(site_description, 2, anyNA)] # numberAnimalAdult; numberAnimalYoung; fieldAreaHA; farmGrazingAreaHa
# site_description[is.na(site_description$numberAnimalsAdult),] # Missing values from 2020 farmer interviews, replaced by values from Margit Reiersen (2019). Bærekraft i Vestnorsk Landbruk - En deskriptiv studie av landbruket i Nordhordland Biosfæreområdet og bøndenes syn på bærekraft i landbruket. https://hdl.handle.net/1956/20820
site_description <- site_description |> 
  mutate(numberAnimalsAdult = ifelse(siteID == "ic2", 37, numberAnimalsAdult)) |> 
  mutate(numberAnimalsAdult = ifelse(siteID == "us1", 4, numberAnimalsAdult)) |> 
  mutate(numberAnimalsAdult = ifelse(siteID == "us4", 66, numberAnimalsAdult)) |> 
  mutate(numberAnimalsAdult = ifelse(siteID == "is5", 90, numberAnimalsAdult)) |> 
  mutate(numberAnimalsAdult = ifelse(siteID == "os7", 39, numberAnimalsAdult)) |> 
  mutate(numberAnimalsAdult = ifelse(siteID == "ig3", 109, numberAnimalsAdult)) 
  # no information for us6
# site_description[is.na(site_description$numberAnimalsYoung),] # Missing values from 2020 farmer interviews, replaced by values from @reiersenBaerekraftVestnorskLandbruk2019
site_description <- site_description |> 
  mutate(numberAnimalsYoung = ifelse(siteID == "ic2", 17, numberAnimalsYoung)) |> 
  mutate(numberAnimalsYoung = ifelse(siteID == "us1", 10, numberAnimalsYoung)) |> 
  mutate(numberAnimalsYoung = ifelse(siteID == "us4", 63, numberAnimalsYoung)) |> 
  mutate(numberAnimalsYoung = ifelse(siteID == "is5", 181, numberAnimalsYoung)) |> 
  mutate(numberAnimalsYoung = ifelse(siteID == "os7", 14, numberAnimalsYoung)) |> 
  mutate(numberAnimalsYoung = ifelse(siteID == "ig3", 135, numberAnimalsYoung)) 
  # no information for US6
# site_description[is.na(site_description$fieldAreaHa),] #validated - No fenced areas in the mountains
# site_description[is.na(site_description$farmGrazingAreaHa),] #validated - Applicable for infields only

# Clean data export
write_csv(site_description, "data/cleandata/tradmod_nbr_sitedescription_clean.csv")
write_csv(site_description, "data/repodata/tradmod_nbr_sitedescription.csv")
osf_upload(target_dir, path = "data/cleandata/tradmod_nbr_sitedescription_clean.csv")

#### 20x20 SAMPLING AREA ####

# Raw datasets
## Description of the representative 20 m x 20 m sampling areas
sampling_area_raw <- read_excel(path = "data/rawdata/tradmod_nbr_rawsamplingarea.xlsx")

# Desired variables
## siteID - Site identification code
## eventDate - Date of data collection
## numberLivestockPaths - Number of paths created by the livestock in the sampling area
## lengthLivestockPathM - Total length of livestock path in the sampling area in meters
## elevationMasl - Elevation at the highest point of the sampling area in meters above sea level
## slopeAngleDegree - Slope angle from the highest point to the lowest point of the sampling area in degree
## slopeAspectDegree - Slope aspect from the highest point to the lowest point of the sampling area in degree
## percentRock - Estimated percentage cover of exposed rock in the sampling area
## percentMud - Estimated percentage cover of visible mud in the sampling area
## percentTreeTallShrubs - Estimated percentage cover of trees and shrubs over 1 m in the sampling area
## percentLowShrubs - Estimated percentage cover of shrubs under 1 m in the sampling area
## percentForbs - Estimated percentage cover of forbs in the sampling area
## percentMonocotyledons - Estimated percentage cover of monocotyledons (grasses, rushes, sedges) in the sampling area
## percentBryophytes - Estimated percentage cover of bryophytes (mosses, liverworts) in the sampling area
## percentFerns - Estimated percentage cover of ferns in the sampling area
## percentLichens - Estimated percentage cover of lichens in the sampling area
## commentsRecording - Contextual comments during data recording

# Variable names

## R-friendly with janitor package
sampling_area_raw <- sampling_area_raw %>% 
  clean_names("lower_camel")

## Consistent & FAIR
names(sampling_area_raw) <- gsub("siteId", "siteID", names(sampling_area_raw))
names(sampling_area_raw) <- gsub("recordingDate", "eventDate", names(sampling_area_raw))
names(sampling_area_raw) <- gsub("numberPaths", "numberLivestockPaths", names(sampling_area_raw))
names(sampling_area_raw) <- gsub("totalLengthPathM", "lengthLivestockPathM", names(sampling_area_raw))
names(sampling_area_raw) <- gsub("elevationMax", "elevationMasl", names(sampling_area_raw))
names(sampling_area_raw) <- gsub("generalSlope", "slopeAngleDegree", names(sampling_area_raw))
names(sampling_area_raw) <- gsub("aspectDegree", "slopeAspectDegree", names(sampling_area_raw))
names(sampling_area_raw) <- gsub("percentHerbs", "percentForbs", names(sampling_area_raw))
names(sampling_area_raw) <- gsub("percentFern", "percentFerns", names(sampling_area_raw))
names(sampling_area_raw) <- gsub("percentLichen", "percentLichens", names(sampling_area_raw))
names(sampling_area_raw) <- gsub("comments", "commentsRecording", names(sampling_area_raw))

# Dataset

## Variable selection to avoid redundancy and preserve anonymity
sampling_area <- subset(
  sampling_area_raw, select = -c(
    # preserve anonymity
    team,
    # redundant with site_description
    latitude1,
    longitude1,
    latitude2,
    longitude2,
    # redundant with elevationMax
    elevationMin,
    # redundant with slopeAspectDegree
    aspect
  )
)

# Variable format

## Variable types (num/chr)
# str(sampling_area) #validated
## Standard date according to ISO 8601-1:2019
sampling_area$eventDate <- as.POSIXct(sampling_area$eventDate, format = "%d.%m.%Y")
## Duplicate check
# get_dupes(sampling_area) #validated

## Character variables - desirable categories, NAs, misprints

### Consistent lower camel
sampling_area <- sampling_area %>% 
  mutate_if(is.character, tolower)

### Categories & distribution
# table(sampling_area$siteID) #validated - uc1 site (bog) to be removed
sampling_area <- filter(sampling_area, siteID != "uc1")

# Clean data export
write_csv(sampling_area, "data/cleandata/tradmod_nbr_samplingarea_clean.csv")
write_csv(sampling_area, "data/repodata/tradmod_nbr_samplingarea.csv")
osf_upload(target_dir, path = "data/cleandata/tradmod_nbr_samplingarea_clean.csv")

#### NON-DESTRUCTIVE SUBPLOTS - GROUND COVER ####

# Raw datasets
## 1 m^2^ ground cover in non-destructive subplots (15 per site)
ground_cover_raw <- read_excel(path = "data/rawdata/tradmod_nbr_rawgroundcover.xlsx")

# Desired variables
## siteID - Field identification code for data collection
## plotID - Plot identification code for data collection
## subplotID - Subplot identification code for data collection
## percentBareGround - Estimated percentage cover of bare ground in the subplot
## percentRock - Estimated percentage cover of exposed rock in the subplot
## percentLitter - Estimated percentage cover of litter in the subplot
## percentDeadWood - Estimated percentage cover of dead wood in the subplot
## percentBryophytes - Estimated percentage cover of bryophytes in the subplot
## percentVascular - Estimated percentage cover of vascular plants in the subplot
## percentLichens - Estimated percentage cover of lichens in the subplot
## percentBlossom - Estimated percentage cover of flower blossom in the subplot
## blossomSp1-blossomSp5 - Plant species with blossoms in the subplot when applicable
## percentDung - Estimated percentage cover of dung pellets or pads in the subplot
## avgVegetationHeightCm - Average vegetation height in the subplot in cm
## maxVegetationHeightCm - Maximum vegetation height in the subplot in cm
## commentsRecording - Contextual comments during data recording

# Variable names & structure

## R-friendly with janitor package
ground_cover_raw <- ground_cover_raw %>% 
  clean_names("lower_camel")

## Consistent & FAIR
names(ground_cover_raw) <- gsub("site", "siteID", names(ground_cover_raw))
names(ground_cover_raw) <- gsub("plotId", "subplotID", names(ground_cover_raw))
names(ground_cover_raw) <- gsub("bareSoil", "percentBareGround", names(ground_cover_raw))
names(ground_cover_raw) <- gsub("rocks", "percentRock", names(ground_cover_raw))
names(ground_cover_raw) <- gsub("litter", "percentLitter", names(ground_cover_raw))
names(ground_cover_raw) <- gsub("deadWood", "percentDeadWood", names(ground_cover_raw))
names(ground_cover_raw) <- gsub("bryophytes", "percentBryophytes", names(ground_cover_raw))
names(ground_cover_raw) <- gsub("vascular", "percentVascular", names(ground_cover_raw))
names(ground_cover_raw) <- gsub("lichen", "percentLichens", names(ground_cover_raw))
names(ground_cover_raw) <- gsub("blossomCover", "percentBlossom", names(ground_cover_raw))
names(ground_cover_raw) <- gsub("dung", "percentDung", names(ground_cover_raw))
names(ground_cover_raw) <- gsub("vgMeanHeightCm", "avgVegetationHeightCm", names(ground_cover_raw))
names(ground_cover_raw) <- gsub("vgMaxHeightCm", "maxVegetationHeightCm", names(ground_cover_raw))
names(ground_cover_raw) <- gsub("comment", "commentsRecording", names(ground_cover_raw))

## New plotID variable
ground_cover_raw <- ground_cover_raw %>% 
  mutate(plotID = substr(subplotID, 1, 6))

# Dataset

## Variable selection to avoid redundancy
ground_cover <- subset(
  ground_cover_raw, select = -c(
    # redundant with sampling_area
    date,
    # redundant with plant community data
    plantSpeciesRichness
  )
)

## Column rearrange
ground_cover <- ground_cover |> 
  relocate(plotID, .after = siteID) |> 
  relocate(subplotID, .after = plotID)

# Variable format

## Variable types (num/chr)
# str(ground_cover) #validated
## Duplicate check
# get_dupes(ground_cover) #validated

## Character variables - desirable categories, NAs, misprints

### Consistent lower typo
ground_cover <- ground_cover %>%
  mutate_if(is.character, tolower)

### Categories & distribution
# table(ground_cover$siteID) #validated - uc1 site (bog) to be removed
ground_cover <- filter(ground_cover, siteID != "uc1")
# table(ground_cover$plotID) #validated
# table(ground_cover$blossomSp1) # latin names check
ground_cover <- ground_cover |> 
  # Cirsium palustre misprint
  mutate(blossomSp1 = dplyr::recode(blossomSp1, "cirsium palustris" = "cirsium palustre")) %>% 
  # Only Achillea millefolium was recorded in is1-p3-n3
  mutate(blossomSp1 = dplyr::recode(blossomSp1, "alchemilla millefolium" = "achillea millefolium"))
table(ground_cover$blossomSp2) # latin names check
ground_cover <- ground_cover |> 
  # Leontodon saxatile wrong id
  mutate(blossomSp2 = dplyr::recode(blossomSp2, "leontodon saxatile" = "leontodon autumnalis"))
# table(ground_cover$blossomSp3) #validated
# table(ground_cover$blossomSp4) #validated
# table(ground_cover$blossomSp5) #validated

### NA check
# colnames(ground_cover)[apply(ground_cover, 2, anyNA)] #validated - only blossom species ID

## Clean data export
write_csv(ground_cover, "data/cleandata/tradmod_nbr_groundcover_clean.csv")
write_csv(ground_cover, "data/repodata/tradmod_nbr_groundcover.csv")
osf_upload(target_dir, path = "data/cleandata/tradmod_nbr_groundcover_clean.csv")


#### DESTRUCTIVE SUBPLOTS - SOIL PENETRATION TESTS ####

# Raw datasets
## Soil penetration tests in destructive subplots (2 per subplot, 24 per site)
soil_pene_raw <- read_excel(path = "data/rawdata/tradmod_nbr_rawsoilpenetration.xlsx")

# Desired variables
## siteID - Field identification code for data collection
## plotID - Plot identification code for data collection
## subplotID - Subplot identification code for data collection
## recordID - Identification code for individual penetration tests
## rodLengthCm - Total length of the dropping stick before soil penetration tests in cm
## soilPenetrationDepthCm - Soil penetration depth of a sharpened metal rod of 43.4 cm length (diam. 2.2 cm; weight 1.3 kg) dropped from 1 m above ground in cm
## bedrockHit - If the penetration stick hit the bedrock during the test (yes/no)
## commentsRecording - Contextual comments during data recording

# Variable names & structure

## R-friendly with janitor package
soil_pene_raw <- soil_pene_raw %>% 
  clean_names("lower_camel")

## Consistent & FAIR
names(soil_pene_raw) <- gsub("site", "siteID", names(soil_pene_raw))
names(soil_pene_raw) <- gsub("plotId", "subplotID", names(soil_pene_raw))
names(soil_pene_raw) <- gsub("stickHeight", "rodLengthCm", names(soil_pene_raw))
names(soil_pene_raw) <- gsub("comments", "commentsRecording", names(soil_pene_raw))

## New plot & record ID variables
soil_pene_raw <- soil_pene_raw %>%
  mutate(plotID = substr(subplotID, 1, 6)) %>%
  # create recordID to identify left/right tests within subplots
  mutate(recordID = ifelse(
    leftRight == "left",
    paste(subplotID, "r1", sep = "-"),
    paste(subplotID, "r2", sep = "-")
  ))

# Dataset

## Variable selection to avoid redundancy
soil_pene <- subset(
  soil_pene_raw, select = -c(
    # redundant with sampling_area
    date,
    # redundant with recordID
    leftRight
  )
)

## Column rearrange
soil_pene <- soil_pene |> 
  relocate(plotID, .after = siteID) |> 
  relocate(recordID, .after = subplotID) |> 
  relocate(rodLengthCm, .after = recordID)

# Variable format

## Variable types (num/chr)
# str(soil_pene) #validated
## Duplicate check
# get_dupes(soil_pene) #validated

## Lower case character variables
soil_pene <- soil_pene %>%
  mutate_if(is.character, tolower)

# Clean data export
write_csv(soil_pene, "data/cleandata/tradmod_nbr_soilpenetration_clean.csv")
write_csv(soil_pene, "data/repodata/tradmod_nbr_soilpenetration.csv")
osf_upload(target_dir, path = "data/cleandata/tradmod_nbr_soilpenetration_clean.csv")

#### DESTRUCTIVE SUBPLOTS - BULK DENSITY & GRAVIMETRIC WATER CONTENT ####

# Raw datasets
# Bulk density in destructive subplots (3 per subplot, 36 per site)
soil_bulk_raw <- read_excel(path = "data/rawdata/tradmod_nbr_rawbulkdensity.xlsx", na="NA")

# Desired variables
## siteID - Field identification code for data collection
## plotID - Plot identification code for data collection
## subplotID - Subplot identification code for data collection
## recordID - Identification code for individual bulk density cores
## coreVolCm3 - Core volume corrected for gaps in cm3
## weight0hG - Fresh soil core weight in g
## weightSatG - Water saturated soil core weight in g
## weight24hG - Soil core weight after 24h air drying in g
## weight48hG - Soil core weight after 48h air drying in g
## weightDryG - Soil core weight after 48h oven drying at 105°C in g
## commentsProcessing - Additional contextual information during sample processing

# Variable names & structure

## R-friendly with janitor package
soil_bulk_raw <- soil_bulk_raw %>% 
  clean_names("lower_camel")

## Consistent & FAIR
names(soil_bulk_raw) <- gsub("site", "siteID", names(soil_bulk_raw))
names(soil_bulk_raw) <- gsub("plotId", "plotID", names(soil_bulk_raw))
names(soil_bulk_raw) <- gsub("bdCoreId", "recordID", names(soil_bulk_raw))
names(soil_bulk_raw) <- gsub("coreVol", "coreVolCm3", names(soil_bulk_raw))
names(soil_bulk_raw) <- gsub("w0", "weight0h", names(soil_bulk_raw))
names(soil_bulk_raw) <- gsub("wsat", "weightSatG", names(soil_bulk_raw))
names(soil_bulk_raw) <- gsub("w24H", "weight24hG", names(soil_bulk_raw))
names(soil_bulk_raw) <- gsub("w48H", "weight48hG", names(soil_bulk_raw))
names(soil_bulk_raw) <- gsub("wdry", "weightDryG", names(soil_bulk_raw))
names(soil_bulk_raw) <- gsub("cheesecloth", "weightCheeseclothG", names(soil_bulk_raw))

## Consistent plot, subplot & record ID variables
soil_bulk_raw <- soil_bulk_raw %>%
  mutate(plotID = substr(recordID, 1, 6)) %>% 
  mutate(subplotID = substr(recordID, 1, 9)) %>% 
  group_by(subplotID) %>% 
  mutate(recordID = paste(subplotID, row_number(), sep = "-r")) %>% 
  ungroup()

## Correction for weight variables
soil_bulk <- soil_bulk_raw %>% 
  # correction weight core (constant) + cheesecloth (variable) for weight0hG, weightSatG, weight24hG and weight48hG
  mutate(weight0hG = weight0hG - (weightCheeseclothG + 22.7)) %>% 
  mutate(weightSatG = weightSatG - (weightCheeseclothG + 22.7)) %>% 
  mutate(weight24hG = weight24hG - (weightCheeseclothG + 22.7)) %>% 
  mutate(weight48hG = weight48hG - (weightCheeseclothG + 22.7)) %>% 
  # correction weight core only for weightDryG
  mutate(weightDryG = weightDryG - 22.7)

# Dataset

## Variable selection to avoid redundancy and treatment
soil_bulk <- subset(
  soil_bulk, select = c(
    siteID,
    plotID,
    subplotID,
    recordID,
    # corrected volume of soil cores in cm3
    coreVolCm3,
    # corrected soil core weight measurements
    weight0hG,
    weightSatG,
    weight24hG,
    weight48hG,
    weightDryG,
    # sample processing comments
    commentsProcessing
  )
)

## Column rearrange
soil_bulk <- soil_bulk |> 
  relocate(subplotID, .after = plotID) |> 
  relocate(recordID, .after = subplotID)

# Variable format

## Variable types (num/chr)
# str(soil_bulk) #validated
## Duplicate check
# get_dupes(soil_bulk) #validated

## Character variables - desirable categories, NAs, misprints

### Consistent lower typo
soil_bulk <- soil_bulk %>%
  mutate_if(is.character, tolower)

### Categories & distribution
# table(soil_bulk$siteID) #validated - uc1 site (bog) to be removed
soil_bulk <- filter(soil_bulk, siteID != "uc1")
# table(soil_bulk$plotID) #validated

## Numeric variables - min/max, distribution, potential outliers

### Min/max
# test <- soil_bulk |>
#   summarise(
#     tibble(
#       across(
#         where(is.numeric),
#         ~min(.x, na.rm = TRUE),
#         .names = "min_{.col}"
#         ),
#       across(
#         where(is.numeric),
#         ~max(.x, na.rm = TRUE),
#         .names = "max_{.col}")
#       )
#     ) |>
#   transpose() #one negative wSatG value
filter(soil_bulk, weightSatG < 0) #ic3-p1-d3 - value before correction: 10.35 g -> wrong data entry, should be discarded
soil_bulk <- filter(soil_bulk, weightSatG > 0)

### NA check
# colnames(soil_bulk)[apply(soil_bulk, 2, anyNA)] # all variable, check row identification
# soil_bulk[!complete.cases(soil_bulk),] # two missing records (is1-p3-d4-r2 & og1-p3-d2-r1) -> discarded due to lab incident
# soil_bulk <- filter(soil_bulk, recordID != "is1-p3-d4-r2" & recordID != "og1-p3-d2-r1")

## Clean data export

write_csv(soil_bulk, "data/cleandata/tradmod_nbr_soilbulk_clean.csv")
write_csv(soil_pene, "data/repodata/tradmod_nbr_soilbulk.csv")
osf_upload(target_dir, path = "data/cleandata/tradmod_nbr_soilbulk_clean.csv")

#### DESTRUCTIVE SUBPLOTS - SOIL CHEMISTRY ####

# Raw datasets
## Soil chemistry 2019 (3 per plot)
soil_chem_2019 <- read.csv("data/rawdata/tradmod_nbr_rawsoilchemistry2019.txt", sep=";")
## Soil chemistry 2020 (3 per plot)
soil_chem_2020 <- read.csv("data/rawdata/tradmod_nbr_rawsoilchemistry2020.txt", sep=";")
## Soil chemistry 2020 complementary dry matter content
soil_chem_2020_DM <- read_excel(path = "data/rawdata/tradmod_nbr_rawsoilchemistry2020sup.xls")

# Desired variables
## siteID - Field identification code for data collection
## plotID - Plot identification code for data collection
## soilType - Soil type according to sand, clay & humus content
## clayContentClass - Content of clay in soil in percent classes
## lossOnIgnitionPercentDM - Labile carbon content in soil in percent dry matter content
## soilDensityKgL - Soil density in kg per liter
## dryMatterPercent - Dry matter content in the soil in percent weight
## humusPercentDM - Content of humus in soil in percent dry matter content
## humusContentClass - Content of humus in soil in classes
## pH - Soil pH
## availablePMg100g - Concentration of phosphorus in mg in 100 g of soil
## availableKMg100g - Concentration of potassium in mg in 100 g of soil
## availableMgMg100g - Concentration of magnesium in mg in 100 g of soil
## availableCaMg100g - Concentration of calcium in mg in 100 g of soil
## availableNaMg100g - Concentration of sodium in mg in 100 g of soil
## totalNPercentDM - Nitrogen content in percent dry matter content

# Variable names & structure

## R-friendly with janitor package
soil_chem_2019 <- soil_chem_2019 %>% 
  clean_names("lower_camel")
soil_chem_2020 <- soil_chem_2020 %>% 
  clean_names("lower_camel")
soil_chem_2020_DM <- soil_chem_2020_DM %>% 
  clean_names("lower_camel")

## Consistent plotID
names(soil_chem_2019) <- gsub("provenummer", "plotID", names(soil_chem_2019))
names(soil_chem_2020) <- gsub("provenummer", "plotID", names(soil_chem_2020))
names(soil_chem_2020_DM) <- gsub("merking", "plotID", names(soil_chem_2020_DM))

# Dataset

## Variable list & types
# str(soil_chem_2019) # dryMatterPercent & totalNPercentDM missing -> in the PDF version of the document
# str(soil_chem_2020) # dryMatterPercent & totalNPercentDM missing -> dryMatterPercent in soil_chem_2020_DM & totalNPercentDM in the PDF version of the document
# str(soil_chem_2020_DM) # dryMatterPercent as character

## Missing variables

### Soil chemistry 2019 complement from PDF document
complement_2019 <- data.frame(
  plotID = c("OC11", "OC12", "OC13", "OS11", "OS12", "OS13", "OG11", "OG12", "OG13", "OS21", "OS22", "OS23", "OV21", "OV22", "OV23", "IC11", "IC12", "IC13", "IG11", "IG12", "IG13", "IG21", "IG22", "IG23", "IS11", "IS12", "IS13", "IS21", "IS22", "IS23", "IC21", "IC22", "IC23", "IV11", "IV12", "IV13", "UG11", "UG12", "UG13", "UG21", "UG22", "UG23", "US11", "US12", "US13", "US21", "US22", "US23", "US31", "US32", "US33", "US41", "US42", "US43"),
  dryMatterPercent = c(68.9, 66.7, 70.8, 96.8, 97.4, 97, 94.2, 94.9, 95.7, 95.6, 95.6, 95.5, 88.7, 93, 93.5, 96.2, 95.4, 95.8, 94.8, 95.4, 95.1, 93.6, 92.9, 94.4, 94.8, 94.4, 94.9, 94.7, 93.5, 93.7, 95.1, 95, 93.3, 96.7, 96.4, 97.1, 83.8, 89.1, 90.6, 94.8, 94.3, 90.6, 95.2, 94.5, 89, 94.6, 90.7, 94.3, 86.7, 93.5, 91.3, 92.9, 94.4, 93),
  totalNPercentDM = c(1.98, 2.08, 1.46, 0.28, 0.29, 0.34, 0.88, 0.65, 0.59, 0.54, 0.63, 0.62, 1.14, 0.61, 0.72, 0.5, 0.62, 0.5, 0.4, 0.45, 0.51, 0.76, 0.83, 0.74, 0.64, 0.62, 0.67, 0.59, 0.64, 0.92, 0.64, 0.7, 0.92, 0.52, 0.55, 0.71, 1.78, 1.53, 1.41, 0.71, 0.78, 1.26, 0.66, 0.63, 1.57, 0.72, 1.2, 0.94, 1.6, 0.62, 0.86, 1.08, 0.84, 0.67)
)
soil_chem_2019 <- full_join(soil_chem_2019, complement_2019)

### Soil chemistry 2020 complement from PDF document & soil_chem_2020_DM
#### totalNPercentDM
complement_2020 <- data.frame(
  plotID = c("OC21", "OC22", "OC23", "OC31", "OC32", "OC33", "OC41", "OC42", "OC43", "OC51", "OC52", "OC53", "OG21", "OG22", "OG23", "OG31", "OG32", "OG33", "OG51", "OG52", "OG53", "OG61", "OG62", "OG63", "IG31", "IG32", "IG33", "IS31", "IS32", "IS33", "IS41", "IS42", "IS43", "IS51", "IS52", "IS53", "OS31", "OS32", "OS33", "OS41", "OS42", "OS43", "OS51", "OS52", "OS53", "OS61", "OS62", "OS63", "OS71", "OS72", "OS73", "OS81", "OS82", "OS83", "OS91", "OS92", "OS93", "IC31", "IC32", "IC33", "IC41", "IC42", "IC43", "IC51", "IC52", "IC53", "OG41", "OG42", "OG43", "US51", "US52", "US53", "US61", "US62", "US63"),
  totalNPercentDM = c(0.25, 0.32, 0.33, 0.88, 1.13, 0.84, 0.54, 0.63, 0.63, 0.63, 0.76, 1.26, 0.69, 0.34, 0.47, 1.97, 1.4, 2.04, 1.57, 0.87, 0.42, 0.53, 0.5, 0.4, 0.27, 0.73, 0.5, 0.68, 0.95, 0.69, 0.41, 0.93, 0.42, 1.04, 1.21, 1.66, 0.69, 0.53, 0.5, 0.42, 0.3, 0.35, 0.61, 0.48, 0.42, 0.39, 0.4, 0.41, 1.21, 1.5, 1.82, 1.77, 1.96, 1.51, 0.76, 0.84, 0.63, 0.61, 0.77, 0.68, 0.31, 0.45, 0.39, 0.55, 1.33, 1.27, 0.56, 0.45, 0.27, 0.79, 0.85, 0.97, 0.65, 0.56, 1.22)
)
soil_chem_2020 <- full_join(soil_chem_2020, complement_2020)
#### dryMatterPercent
names(soil_chem_2020_DM) <- gsub("torrstoffG100G", "dryMatterPercent", names(soil_chem_2020_DM)) # Consistent variable name
soil_chem_2020_DM$dryMatterPercent <- as.numeric(soil_chem_2020_DM$dryMatterPercent) # Make variable as numeric
soil_chem_2020 <- left_join(soil_chem_2020, subset(soil_chem_2020_DM, select = c(plotID, dryMatterPercent)))

## Binding 2019 and 2020 datasets
soil_chem <- full_join(soil_chem_2019, soil_chem_2020)

## Remove empty columns
soil_chem <- soil_chem %>% 
  remove_empty()

## Consistent ID variables
soil_chem$plotID <- paste(substr(soil_chem$plotID, 1, 3), substr(soil_chem$plotID, 4, 4), sep= "-p")
soil_chem$siteID <- substr(soil_chem$plotID, 1, 3)

## Consistent & FAIR variable names
names(soil_chem) <- gsub("jordart", "soilType", names(soil_chem))
names(soil_chem) <- gsub("leirklasse", "clayContentClass", names(soil_chem))
names(soil_chem) <- gsub("glodetap", "lossOnIgnitionPercentDM", names(soil_chem))
names(soil_chem) <- gsub("volumvekt", "soilDensityKgL", names(soil_chem))
names(soil_chem) <- gsub("mold", "humusPercentDM", names(soil_chem))
names(soil_chem) <- gsub("humusPercentDMklasse", "humusContentClass", names(soil_chem))
names(soil_chem) <- gsub("pAl", "availablePMg100g", names(soil_chem))
names(soil_chem) <- gsub("kAl", "availableKMg100g", names(soil_chem))
names(soil_chem) <- gsub("mgAl", "availableMgMg100g", names(soil_chem))
names(soil_chem) <- gsub("caAl", "availableCaMg100g", names(soil_chem))
names(soil_chem) <- gsub("naAl", "availableNaMg100g", names(soil_chem))

## Selection desirable variables
soil_chem <- subset(
  soil_chem, select = -c(
    arstall,
    # anonymous
    journalnr,
    navn,
    adresse,
    postnr,
    poststed,
    registreringsdato
  )
)

## Column rearrange
soil_chem <- soil_chem |> 
  relocate(siteID, .before = plotID)

## Duplicate check
# get_dupes(soil_chem) #validated

## Site distribution check
# table(soil_chem$siteID) # ov1 missing - in another PDF document

### Adding ov1 plots from PDF document
soil_chem <- soil_chem |> 
  add_row(plotID = "ov1-p1",
          soilType = 13,
          clayContentClass = 1,
          lossOnIgnitionPercentDM = 25.8,
          soilDensityKgL = 0.59,
          humusPercentDM = 25.8,
          humusContentClass = 5,
          pH = 5.4,
          availablePMg100g = 3,
          availableKMg100g = 14,
          availableMgMg100g = 20,
          availableCaMg100g = 31,
          availableNaMg100g = 6,
          dryMatterPercent = 0.5,
          totalNPercentDM = 0.44,
          siteID = "ov1"
  ) %>% 
  add_row(plotID = "ov1-p2",
          soilType = 13,
          clayContentClass = 1,
          lossOnIgnitionPercentDM = 26.0,
          soilDensityKgL = 0.74,
          humusPercentDM = 26.0,
          humusContentClass = 5,
          pH = 4.9,
          availablePMg100g = 3,
          availableKMg100g = 13,
          availableMgMg100g = 15,
          availableCaMg100g = 21,
          availableNaMg100g = 5,
          dryMatterPercent = 91.4,
          totalNPercentDM = 0.51,
          siteID = "ov1"
  ) %>% 
  add_row(plotID = "ov1-p3",
          soilType = 14,
          clayContentClass = 1,
          lossOnIgnitionPercentDM = 43.2,
          soilDensityKgL = 0.38,
          humusPercentDM = 43.2,
          humusContentClass = 6,
          pH = 5.0,
          availablePMg100g = 3,
          availableKMg100g = 12,
          availableMgMg100g = 14,
          availableCaMg100g = 16,
          availableNaMg100g = 5,
          dryMatterPercent = 85.4,
          totalNPercentDM = 0.72,
          siteID = "ov1"
  )
  
## Character variables - desirable categories, NAs, misprints

### Consistent lower camel
soil_chem <- soil_chem %>% 
  mutate_if(is.character, tolower)

### Explicit category names for class variables from Eurofins classification
soil_chem <- soil_chem %>% 
  mutate(
    soilType = ifelse(
      soilType == 2, "medium-sand", ifelse(
        soilType == 3, "fine-sand", ifelse(
          soilType == 5, "silty-medium-sand", ifelse(
            soilType == 6, "silty-fine-sand", ifelse(
              soilType == 13, "mineral-mixed-humus-soil", "organic-soil"
            )
          )
        )
      )
    )
  ) %>% 
  mutate(
    clayContentClass = ifelse(clayContentClass == 1, "0-5%", "5-10%")
  ) %>% 
  mutate(
    humusContentClass = ifelse(
      humusContentClass == 5, "mineral-mixed-humus", ifelse(
        humusContentClass == 6, "organic-soil", "moderately-humus-rich"
      )
    )
  )

### Categories & distribution
# table(soil_chem$soilType) #validated
# table(soil_chem$clayContentClass) #validated
# table(soil_chem$humusContentClass) #validated

## Numeric variables - min/max, distribution, potential outliers

### Min/max
# test <- soil_chem |>
#   summarise(
#     tibble(
#       across(
#         where(is.numeric),
#         ~min(.x, na.rm = TRUE),
#         .names = "min_{.col}"
#         ),
#       across(
#         where(is.numeric),
#         ~max(.x, na.rm = TRUE),
#         .names = "max_{.col}")
#       )
#     ) |>
#   transpose() # Check max Ca over 1000 mg/100g

## Export clean data in new excel file
write_csv(soil_chem, "data/cleandata/tradmod_nbr_soilchemistry_clean.csv")
write_csv(soil_chem, "data/repodata/tradmod_nbr_soilchemistry.csv")
osf_upload(target_dir, path = "data/cleandata/tradmod_nbr_soilchemistry_clean.csv")


#### DESTRUCTIVE SUBPLOTS - SOIL MESOFAUNA ####

# Raw datasets
## Acari and collembola abundance
soil_mesobio_raw <- read_excel(path = "data/rawdata/tradmod_nbr_rawmesocommunity.xlsx", na="NA")
## Soil core height
soil_mesocore_raw <- read_excel(path = "data/rawdata/tradmod_nbr_rawmesofaunacore.xlsx", na="NA")

# Desired variables
## siteID - Field identification code for data collection
## plotID - Plot identification code for data collection
## subplotID - Subplot identification code for data collection
## coreVolCm3 - Soil core volume in cm3
## acariCount - Total Acari count in soil cores
## collembolaCount - Total Collembola abundance in soil cores
## commentsSampling - Additional contextual information during sampling
## commentsProcessing - Additional contextual information during sample processing

# Consistency and reproducibility

## Variable types
# str(soil_mesobio_raw) # need to rename comments, siteID and plotID should also be added
# str(soil_mesocore_raw) # need to rename comments, siteID and plotID should also be added

## R-friendly with janitor package
soil_mesobio_raw <- soil_mesobio_raw %>% 
  clean_names("lower_camel")
soil_mesocore_raw <- soil_mesocore_raw %>% 
  clean_names("lower_camel")

## Variable names
names(soil_mesobio_raw) <- gsub("sampleNameOnPot", "subplotID", names(soil_mesobio_raw))
names(soil_mesobio_raw) <- gsub("acari", "acariCount", names(soil_mesobio_raw))
names(soil_mesobio_raw) <- gsub("collembola", "collembolaCount", names(soil_mesobio_raw))
names(soil_mesobio_raw) <- gsub("x5", "commentsProcessing", names(soil_mesobio_raw))
names(soil_mesocore_raw) <- gsub("site", "siteID", names(soil_mesocore_raw))
names(soil_mesocore_raw) <- gsub("plotId", "subplotID", names(soil_mesocore_raw))
names(soil_mesocore_raw) <- gsub("comment", "commentsSampling", names(soil_mesocore_raw))

## ID and replication
# table(soil_mesobio_raw$subplotID) # includes samples from the OY experiment
# table(soil_mesocore_raw$subplotID) # consistent code
soil_mesobio_raw <- soil_mesobio_raw |> 
  # replace code ID for samples included in the tradmod-nbr survey
  mutate(subplotID = dplyr::recode(subplotID, "ØY-R1-T2-D1" = "OV1-P1-D1")) |> 
  mutate(subplotID = dplyr::recode(subplotID, "ØY-R1-T3-D1" = "OV1-P2-D1")) |> 
  mutate(subplotID = dplyr::recode(subplotID, "ØY-GK-T4-D1" = "OV1-P3-D1")) |> 
  # remove samples only associated with the OY experiment
  filter(!grepl("ØY", subplotID))

# Dataset

## Data merging
soil_meso <- dplyr::full_join(soil_mesobio_raw, soil_mesocore_raw)

## New plotID variable
soil_meso <- soil_meso |> 
  mutate(plotID = substr(subplotID, 1, 6))

## New coreVolCm3 variable
soil_meso <- soil_meso |> 
  mutate(coreVolCm3 = 3.14*(5.25*5.25)*coreDepthCm)

## Selection desired variables
soil_meso <- subset(
  soil_meso, select = -c(
    # anonymous
    counter,
    # redundant with site description dataset
    date,
    # redundant with coreVolCm3
    coreDepthCm
    )
)

## Column rearrange
soil_meso <- soil_meso |> 
  relocate(siteID, .before = subplotID) |> 
  relocate(plotID, .after = siteID) |> 
  relocate(coreVolCm3, .after = subplotID) |> 
  relocate(commentsProcessing, .after = commentsSampling)

## Duplicate check
# get_dupes(soil_meso) #validated

## Check comment anonymity
# unique(soil_meso$commentSampling) #validated
# unique(soil_meso$commentProcessing) #validated

## Lower case character variables
soil_meso <- soil_meso %>%
  mutate_if(is.character, tolower)

## Clean data export
write_csv(soil_meso, "data/cleandata/tradmod_nbr_soilmesofauna_clean.csv")
write_csv(soil_meso, "data/repodata/tradmod_nbr_soilmesofauna.csv")
osf_upload(target_dir, path = "data/cleandata/tradmod_nbr_soilmesofauna_clean.csv")


#### DESTRUCTIVE SUBPLOTS - ABOVEGROUND BIOMASS ####

# Raw datasets
## Aboveground biomass (3 per plot)
agb_raw <- read_excel(path = "data/rawdata/tradmod_nbr_rawabovegroundbiomass.xlsx", na="NA")

# Desired variables
## siteID - Field identification code for data collection
## plotID - Plot identification code for data collection
## subplotID - Subplot identification code for data collection
## functionalType - Plant functional type (values: woody; forbs; monocotyledons; cryptogams; ferns)
## biomassDryWeightG - Aboveground biomass weight after 48H drying in the oven at 105C

# Consistency and reproducibility

## Variable types
# str(agb_raw) #validated

## R-friendly with janitor package
agb_raw <- agb_raw |>  
  clean_names("lower_camel")

## Variable names
names(agb_raw) <- gsub("sampleId", "subplotID", names(agb_raw))
names(agb_raw) <- gsub("comments", "commentsProcessing", names(agb_raw))

## ID and replication
# table(agb_raw$subplotID) # one entry with missing label (OS5-?-?), which does not match a potential missing bag from other OS5 samples - to be removed
agb_raw <- agb_raw |> 
  filter(subplotID != "OS5-?-?")

## New plotID and siteID variables
agb_raw <- agb_raw |> 
  mutate(plotID = substr(subplotID, 1, 6)) |>
  mutate(siteID = substr(subplotID, 1, 3))

## Aboveground biomass weight - removal standard bag weight
agb_raw <- agb_raw |> 
  mutate(bagType = replace_na(bagType, "not recorded")) |> 
  mutate(biomassDryWeightG = ifelse(
    bagType == "little brown enveloppe", biomassBagG - 1.65, ifelse(
      bagType == "white paper bag", biomassBagG - 4.44, ifelse(
        bagType == "Brown paper bag", biomassBagG - 7.92, ifelse(
          bagType == "big brown bag", biomassBagG - 39.11, dryWeightG
        )
      )
    )
  ))

# Dataset

## Selection desired variables
agb_clean <- subset(
  agb_raw, select = -c(
    # anonymous
    who,
    # bag weight correction
    biomassBagG,
    bagType,
    dryWeightG
  )
)

## Column rearrange
agb_clean <- agb_clean |> 
  relocate(plotID, .before = subplotID) |> 
  relocate(siteID, .before = plotID) |> 
  relocate(biomassDryWeightG, .after = functionalType)

## Missing site check
length(table(agb_clean$siteID)) # 27 sites
table(agb_clean$siteID)

## Duplicate check
#get_dupes(agb_clean) #validated

## Check comment anonymity
# unique(agb_clean$commentSampling) #validated

# Character variables

## Lower case
agb_clean <- agb_clean %>%
  mutate_if(is.character, tolower)

## Functional type
# unique(agb_clean$functionalType) # Inconsistent categories
agb_clean <- agb_clean |> 
  mutate(functionalType = dplyr::recode(functionalType, "grasses" = "monocotyledon")) |> 
  mutate(functionalType = dplyr::recode(functionalType, "graminoids" = "monocotyledon")) |> 
  mutate(functionalType = dplyr::recode(functionalType, "graminioids" = "monocotyledon")) |> 
  mutate(functionalType = dplyr::recode(functionalType, "graminiods" = "monocotyledon")) |> 
  mutate(functionalType = dplyr::recode(functionalType, "herbs" = "forb")) |>
  mutate(functionalType = dplyr::recode(functionalType, "forbs" = "forb")) |>
  mutate(functionalType = dplyr::recode(functionalType, "fern" = "fern")) |> 
  mutate(functionalType = dplyr::recode(functionalType, "moss" = "bryophyte")) |> 
  mutate(functionalType = dplyr::recode(functionalType, "Moss" = "bryophyte")) |> 
  mutate(functionalType = dplyr::recode(functionalType, "bryo" = "bryophyte")) |> 
  mutate(functionalType = dplyr::recode(functionalType, "mosses" = "bryophyte")) |> 
  mutate(functionalType = dplyr::recode(functionalType, "leaf litter" = "litter")) |> 
  mutate(functionalType = dplyr::recode(functionalType, "lichens" = "lichen")) |> 
  mutate(functionalType = dplyr::recode(functionalType, "club mosses" = "lycophyte")) |> 
  mutate(functionalType = dplyr::recode(functionalType, "lycopodium" = "lycophyte")) |> 
  mutate(functionalType = dplyr::recode(functionalType, "huperzia selago" = "lycophyte")) |> 
  mutate(functionalType = dplyr::recode(functionalType, "diphasiastrum alpinum" = "lycophyte")) |> 
  mutate(functionalType = dplyr::recode(functionalType, "selaginella selaginoides" = "lycophyte")) |> 
  # mutate(functionalType = dplyr::recode(functionalType, "lycophytes" = "cryptogams")) |> 
  # mutate(functionalType = dplyr::recode(functionalType, "bryophytes" = "cryptogams")) |> 
  mutate(functionalType = dplyr::recode(functionalType, "bryo/litter" = "mix bryophyte litter")) # incomplete sorting

## Numeric var - Check min/max, distribution and potential outliers

# Check for duplicates in weights
dupli <- agb_clean |>
  group_by(subplotID, plotID, siteID, functionalType) |> 
  summarise(n = n(), .groups = "drop") |> 
  filter(n > 1L)
unique(dupli$subplotID) # 8 duplicates

# OS2-P1-D1 monocotyledons, OS2-P2-D3 forbs & monocotyledons
# filter(biomass_full, SampleID == "OS2-P1-D1")
# filter(biomass_full, SampleID == "OS2-P2-D3")
# filter(biomass_full, SiteID == "OS2" & FunctionalType == "monocotyledons")
# filter(biomass_full, SiteID == "OS2" & FunctionalType == "forbs")
# Check on comments -> sample sorted in two half separatly -> weights should be summed

# US4 lycophytes
# filter(biomass_full, SampleID == "US4-P1-D1")
# filter(biomass_full, SampleID == "US4-P1-D2")
# filter(biomass_full, SampleID == "US4-P1-D3")
# filter(biomass_full, SampleID == "US4-P1-D4")
# filter(biomass_full, SampleID == "US4-P2-D4")
# filter(biomass_full, SampleID == "US4-P3-D1")
# filter(biomass_full, SiteID == "US4" & FunctionalType == "lycophytes") # duplicates due to renaming -> need to sum up all rows

# Summarise duplicates by sum
agb_clean <- agb_clean |> 
  group_by(siteID, plotID, subplotID, functionalType) |> 
  summarise(biomassDryWeightG = sum(biomassDryWeightG, na.rm = TRUE)) |> 
  ungroup()

# Export clean data in new excel file
write_csv(agb_clean, "data/cleandata/tradmod_nbr_abovegroundbiomass_clean.csv")
write_csv(agb_clean, "data/repodata/tradmod_nbr_abovegroundbiomass.csv")
osf_upload(target_dir, path = "data/cleandata/tradmod_nbr_abovegroundbiomass_clean.csv")


#### NON-DESTRUCTIVE SUBPLOTS - PLANT COMMUNITY ####

# Raw datasets
## Plant species percent cover data
plant_com_raw <- read_excel(path = "data/rawdata/tradmod_nbr_rawplantcommunity.xlsx")

# Desired variables
## siteID - Field identification code for data collection
## plotID - Plot identification code for data collection
## subplotID - Subplot identification code for data collection
## speciesName - Plant species latin name
## percentCover - Estimated percent cover of plant species in 1 m^2^

# Consistency and reproducibility

## Variable names
names(plant_com_raw) <- gsub("Species", "speciesName", names(plant_com_raw))

## Variable types - check if subplot columns numeric only
chrvar <- plant_com_raw |> 
  dplyr::select(where(is.character)) # 2 mismatching column types

### Identification character string
unique(chrvar$`OS2-P2-N4`) # presence of "X"
unique(chrvar$`OS2-P1-N5`) # presence of "X"

### Identification involved species
xcheck <- subset(plant_com_raw, select = speciesName:`OS2-P3-N5`)
xcheck <- xcheck |> 
  filter(`OS2-P2-N4` == "X" | `OS2-P1-N5` == "X") |> 
  remove_empty(which = "cols") # Three species : Festuca rubra; Hypnum cupressiforme; Rhytidiadelphus squarrosus

### Check sum species cover to compare with tradmod_nbr_groundcover
covercheck1 <- subset(plant_com_raw, select = c(speciesName, `OS2-P1-N5`))
covercheck1 <- covercheck1 |> 
  # remove non recorded species
  drop_na() # 50% total bryophyte cover minus 2% P. commune: 48% R. squarrosus + 0.1% H. cupressiforme
covercheck2 <- subset(plant_com_raw, select = c(speciesName, `OS2-P2-N4`))
covercheck2 <- covercheck2 |> 
  # remove non recorded species
  drop_na() |>
  # filter bryophytes & missing
  filter(speciesName != "Rhytidiadelphus squarrosus" & speciesName != "Festuca rubra") |> 
  mutate(`OS2-P2-N4` = as.numeric(`OS2-P2-N4`))
sum(covercheck2$`OS2-P2-N4`) # 92% total vascular plant cover against 92.18% sum species cover: 1% F. rubra with expected overlap - coherent with similarly low cover in os2-p2-n2

# Dataset

## Replacement missing data
plant_com <- plant_com_raw |> 
  mutate(`OS2-P1-N5` = ifelse(
    speciesName == "Rhytidiadelphus squarrosus" & `OS2-P1-N5` == "X", dplyr::recode(`OS2-P1-N5`, "X" = "48"), ifelse(
      speciesName == "Hypnum cupressiforme" & `OS2-P1-N5` == "X", dplyr::recode(`OS2-P1-N5`, "X" = "0.1"), `OS2-P1-N5`
    )
  )) |> 
  mutate(`OS2-P2-N4` = dplyr::recode(`OS2-P2-N4`, "X" = "1")) |> 
  mutate(`OS2-P1-N5` = as.numeric(`OS2-P1-N5`)) |> 
  mutate(`OS2-P2-N4` = as.numeric(`OS2-P2-N4`))

## Large community table - should be transformed in long table
plant_com <- plant_com |> 
  pivot_longer(cols = c(-speciesName), names_to = "subplotID", values_to = "percentCover") |> 
  mutate(siteID = substr(subplotID, 1, 3)) |> 
  mutate(plotID = substr(subplotID, 1, 6)) |>
  # drop empty columns
  drop_na(percentCover)

## Lower case character strings
plant_com <- plant_com |> 
  mutate_if(is.character, tolower)

## Missing site check
length(table(plant_com$siteID)) # 45 sites
table(plant_com$siteID) # uc1 to be removed
plant_com <- plant_com |> 
  filter(siteID != "uc1")

## Duplicate check
get_dupes(plant_com) # 6 duplicates
plant_com <- plant_com |> 
  distinct()

## Column rearrange
plant_com <- plant_com |> 
  relocate(plotID, .before = subplotID) |> 
  relocate(siteID, .before = plotID) |> 
  relocate(speciesName, .after = subplotID)

## Latin name check
unique(arrange(plant_com, speciesName)$speciesName) # several name repetitions + some non-identified species
plant_com <- plant_com |>
  mutate(speciesName = dplyr::recode(speciesName, "antittrichia curtipendula" = "antitrichia curtipendula")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "antrichum undulatum" = "atrichum undulatum")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "braen sp us5-p2" = "bryophyte sp")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "bryum sp" = "bryophyte sp")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "carex ovalis" = "carex leporina")) |>
  mutate(speciesName = dplyr::recode(speciesName, "carex sp2 us2-p2" = "carex sp")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "chamaepericlymenum suecica" = "chamaepericlymenum suecicum")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "chiloscytinus pallenscens" = "chiloscyphus pallescens")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "cuppy moss uc1" = "bryophyte sp")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "gnaphlium sylvaticum" = "gnaphalium sylvaticum")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "golden curly fern ug2-p1" = "bryophyte sp")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "hieracium sp ig3-p1" = "hieracium sp")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "kystkransmose" = "rhytidiadelphus loreus")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "liverwort ug2-p2" = "bryophyte sp")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "luminous liverwort us1-p3" = "bryophyte sp")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "moss nd1 ug1-p1" = "bryophyte sp")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "mystery carex ov1-p1" = "carex sp")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "mystery grass oc5-p1" = "poaceae sp")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "orchid sp" = "orchidaceae sp")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "plagomnium medium" = "plagiomnium medium")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "polytrichiastrum alpinum" = "polytrichastrum alpinum")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "polytrichum juniperirinum" = "polytrichum juniperinum")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "rhacomitrium lanuginosum" = "racomitrium lanuginosum")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "rhacomitrium canescens" = "racomitrium canescens")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "rhacomitrium sudeticum" = "racomitrium sudeticum")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "rhacomitrium affine" = "racomitrium affine")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "saniona uncinata" = "sanionia uncinata")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "skinny pleurocarp is5-p1" = "bryophyte sp")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "sphagunm compactum" = "sphagnum compactum")) |>
  mutate(speciesName = dplyr::recode(speciesName, "sphagnum sp ug2-p2" = "bryophyte sp")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "straminergon straminergon" = "straminergon stramineum")) |> 
  mutate(speciesName = dplyr::recode(speciesName, "unknown shrub us2-p1" = "woody sp"))

# Export clean data in new excel file
write_csv(plant_com, "data/cleandata/tradmod_nbr_plantcommunity_clean.csv")
write_csv(plant_com, "data/repodata/tradmod_nbr_plantcommunity.csv")
osf_upload(target_dir, path = "data/cleandata/tradmod_nbr_plantcommunity_clean.csv")


#### DESTRUCTIVE SUBPLOTS - DUNG-ASSOCIATED BEETLE COMMUNITY ####

# Raw datasets
# Beetle community main dataset, at family level
beetle_com_raw <- read_excel(path = "data/rawdata/tradmod_nbr_rawarthrocommunity.xlsx", na="NA")
# Beetle community complementary dataset, at family level
beetle_com_sup <- read_excel(path = "data/rawdata/tradmod_nbr_rawarthrocommunitysup.xlsx", na="NA")
# Beetle community oygarden dataset, at family level
# beetle_com_oy <- read_excel(path = "data/rawdata/tradmod_nbr_rawarthrocommunityoy.xlsx", na="NA")

# Desired variables beetle dataset
## siteID - Field identification code for data collection
## plotID - Plot identification code for data collection
## subplotID - Subplot identification code for data collection
## samplingStart - First day of the sampling period
## samplingEnd - Last day of the sampling period
## familyName - Beetle family latin name
## indCount - Number of beetles counted in each dung-baited pitfall trap

# Consistency and reproducibility

## Check variable types
# str(beetle_com_raw) # validated
# str(beetle_com_sup) # validated
# str(beetle_com_oy) # validated

## R-friendly with janitor package
beetle_com_raw <- beetle_com_raw |>  
  clean_names("lower_camel")
beetle_com_sup <- beetle_com_sup |>  
  clean_names("lower_camel")
# beetle_com_oy <- beetle_com_oy |>  
#   clean_names("lower_camel")

## Variable names
names(beetle_com_raw) <- gsub("site", "siteID", names(beetle_com_raw))
names(beetle_com_raw) <- gsub("pitfallId", "subplotID", names(beetle_com_raw))
names(beetle_com_raw) <- gsub("scarabidae", "scarabaeidae", names(beetle_com_raw)) #rename families
names(beetle_com_raw) <- gsub("ptilidae", "ptiliidae", names(beetle_com_raw)) #rename families
names(beetle_com_raw) <- gsub("other", "nonIdentifiedColeoptera", names(beetle_com_raw)) #rename families
names(beetle_com_raw) <- gsub("comments", "commentsSampling", names(beetle_com_raw)) #rename families
names(beetle_com_sup) <- gsub("site", "siteID", names(beetle_com_sup))
names(beetle_com_sup) <- gsub("pitfallId", "subplotID", names(beetle_com_sup))
names(beetle_com_sup) <- gsub("curculinoideae", "curculionidae", names(beetle_com_sup)) #rename families
names(beetle_com_sup) <- gsub("chysomelidae", "chrysomelidae", names(beetle_com_sup)) #rename families
names(beetle_com_sup) <- gsub("other", "nonIdentifiedColeoptera", names(beetle_com_sup)) #rename families
# names(beetle_com_oy) <- gsub("scarabidae", "scarabaeidae", names(beetle_com_oy)) #rename families
# names(beetle_com_oy) <- gsub("nonId", "nonIdentifiedColeoptera", names(beetle_com_oy)) #rename families
# names(beetle_com_oy) <- gsub("comments", "commentsSampling", names(beetle_com_oy)) #rename families

# Dataset

## Merging main and complementary datasets
beetle_com <- full_join(beetle_com_raw, beetle_com_sup)

## Selection desired variables
beetle_com <- subset(
  beetle_com, select = -c(
    # anonymous
    whoIdentified,
    # redundant with other columns
    beetle,
    # other arthropods
    spider,
    diptera,
    hemiptera,
    hymenoptera,
    opilion,
    worm,
    slug,
    snail,
    cloporte,
    millipoda,
    orthoptera,
    nonIdentified,
    # redundant with other datasets
    year,
    habitat,
    livestock,
    # redundant with comments
    storage
  )
)

## Sampling period start & end variables

### List sampling periods
unique(beetle_com$samplingPeriod) # missing values
beetle_com[is.na(beetle_com$samplingPeriod),] # 4 sites without sampling periods

### Start and end date variables
beetle_com <- beetle_com |>
  mutate(samplingStart = ifelse(
    samplingPeriod == "26.06-03.07.2019", "2019-06-26", ifelse(
      samplingPeriod == "20-27.06.2019", "2019-06-20", ifelse(
        samplingPeriod == "12-19.07.2019", "2019-07-12", ifelse(
          samplingPeriod == "02-09.08.2019" | samplingPeriod == "02-09/08/2019", "2019-08-02", ifelse(
            samplingPeriod == "02-09.07.2020", "2020-07-02", ifelse(
              samplingPeriod == "03-10.07.2020", "2020-07-03", ifelse(
                samplingPeriod == "10-17.07.2020", "2020-07-10", ifelse(
                  samplingPeriod == "27.07-03.08.2020", "2020-07-27", "2020-08-06"
                )
              )
            )
          )
        )
      )
    )
  )) |> 
  mutate(samplingEnd = ifelse(
    samplingPeriod == "26.06-03.07.2019", "2019-07-03", ifelse(
      samplingPeriod == "20-27.06.2019", "2019-06-27", ifelse(
        samplingPeriod == "12-19.07.2019", "2019-07-19", ifelse(
          samplingPeriod == "02-09.08.2019" | samplingPeriod == "02-09/08/2019", "2019-08-09", ifelse(
            samplingPeriod == "02-09.07.2020", "2020-07-09", ifelse(
              samplingPeriod == "03-10.07.2020", "2020-07-10", ifelse(
                samplingPeriod == "10-17.07.2020", "2020-07-17", ifelse(
                  samplingPeriod == "27.07-03.08.2020", "2020-08-03", "2020-08-13"
                )
              )
            )
          )
        )
      )
    )
  )) 
  
# table(beetle_com$samplingPeriod)
# table(beetle_com$samplingStart)

## Removal sampling period variable
beetle_com <- subset(beetle_com, select = -c(samplingPeriod))

## Lower case character variables
beetle_com <- beetle_com %>%
  mutate_if(is.character, tolower)

## New plotID variable
beetle_com <- beetle_com |> 
  mutate(plotID = substr(subplotID, 1, 6))

## Missing site check
length(table(beetle_com$siteID)) #39 sites, missing 6
table(beetle_com$siteID) # missing sites are OV1 (different sampling design), US3, US4, UG1, UG2 (failed trapping due to overflown traps) and uc1 (not counted)
# table(beetle_com$plotID) # 4 samples per plot - validated

## Missing trap check
missing <- beetle_com |> 
  mutate(beetle = rowSums(across(where(is.numeric)), na.rm = TRUE)) |> 
  filter(beetle == 0) # 9 NAs -> pitfall traps crushed in OC5 (5), OC4 (1), IC5 (1), and water overloaded in US2 (2)

## Duplicate check
# get_dupes(beetle_com) #validated

## Large community table - should be transformed in long table
beetle_com <- beetle_com |> 
  pivot_longer(cols = !c(siteID, plotID, subplotID, samplingStart, samplingEnd, commentsSampling), names_to = "familyName", values_to = "indCount") |> 
  drop_na(indCount)

## Column rearrange
beetle_com <- beetle_com |> 
  relocate(plotID, .before = subplotID) |> 
  relocate(samplingStart, .after = subplotID) |> 
  relocate(samplingEnd, .after = samplingStart) |> 
  relocate(commentsSampling, .after = last_col())

# Export clean data in new excel file
write_csv(beetle_com, "data/cleandata/tradmod_nbr_beetlecommunity_clean.csv")
write_csv(beetle_com, "data/repodata/tradmod_nbr_beetlecommunity.csv")
osf_upload(target_dir, path = "data/cleandata/tradmod_nbr_beetlecommunity_clean.csv")


#### NON-DESTRUCTIVE SUBPLOTS - OTHER ARTHROPOD COMMUNITY ####

# Raw datasets
# Other arthropod community main dataset, at order level
# arthro_com_raw <- read_excel(path = "data/rawdata/NBR_RawArthro.xlsx", na="NA")
# Other arthropod community complementary dataset, at order level 
# arthro_com_sup <- read_excel(path = "data/rawdata/NBR_RawArthroSup.xlsx", na="NA")

# Desired variables
## siteID - Field identification code for data collection
## plotID - Plot identification code for data collection
## subplotID - Subplot identification code for data collection
## speciesName - Plant species latin name
## percentCover - Estimated percent cover of plant species in 1 m^2^

