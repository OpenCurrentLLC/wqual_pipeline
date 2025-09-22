library(dataRetrieval)
library(dplyr)

# read_waterdata_parameter_codes()
# read_waterdata()
# sum_e_coli <- whatWQPdata(characteristicName = "Escherichia coli")

chars <- c(
    'Escherichia coli',
    'Coliforms',
    'Fecal Coliform',
    'Fecal Bacteroidetes',
    'Total nonfecal coliform',
    'Fecal Streptococcus Group Bacteria',
    'Total Coliform',
    'Escherichia coli O157',
    'Enterohemorrhagic Escherichia coli',
    'Escherichia'
)

d <- readWQPdata(
    siteType = 'Stream', characteristicName = 'Escherichia coli', statecode = 'US:01', sampleMedia = c('water', 'Water'), countyCode = '001',
    service = 'ResultWQX3'
)

d <- as_tibble(d)

Location_Identifier
unique(d$Result_Measure)
unique(d$Activity_Media) #search should return just "water" and "Water"
Activity_StartDateTime, Activity_StartDate
Activity_EndDateTime, Activity_EndDateTime
DataQuality_ResultComment, Activity_Comment, LabInfo_LaboratoryComment
Location_HorzCoordStandardizedDatum, ActivityLocation_HorzCoordStandardizedDatum


# If you want to be extra sure you didn't miss variants, do a broader text match on "coli":
sum_coli <- whatWQPdata( characteristicName = c("Escherichia coli", "E. coli"), summary = TRUE )

# Peek at name variants and units observed without downloading full results:
head(sum_e_coli[, c("CharacteristicName","ResultSampleFractionText","ResultMeasure.MeasureUnitCode")])

