# Details about raw data
Raw data are not presented here due to different reasons, which will be explained in later sections. The aim of this file is to explain the structure of raw data in the study, which may help researchers reproduce the results.

Raw data in the study contains these directions:
- Bird observation data
- Population
- Road
- *Nature attractiveness*, Conservation
- Lakes
- Others (location, shape of Sweden on the earth)
  
And the relevant original directory of author's local project can be shown as:
```text
|-- data/
|  |-- raw/
|  |  |-- ebd_sampling_relJan-2026.txt
|  |  |-- HydeoLAKES_polys_v10.gdb.zip
|  |  |-- pop_data/
|  |  |-- road_data/
|  |  |-- conservation_data/
|  |-- interim/
|  |-- processed/
```
The details are in their respective folders. But the main idea is that as long as the same data is presented again in this structure (check scripts in `scripts/00_data_preparation`) and same processing scripts in `scripts/`  being run again in the correct order, the data used in the manuscript will be theoretically reproduced. Here shows details

## eBird Basic Dataset (EBD, Bird observation data)
According to the restriction of [eBird Data Access Terms of Use](https://www.birds.cornell.edu/home/ebird-data-access-terms-of-use) the raw records of eBird sampling events cannot be provided here in the repository. 

The data can be obtained following the instruction on [Use eBird Data and Tools](https://ebird.org/about/use-ebird-data). Data used in the manuscript is called *ebd_sampling_relJan-2026.txt* and was obtained in February 2026. 

## *WorldPop Hub* data (Population)
Due to large sizes these data are not provided here in the repository.
The data (.tif) from 2016-2025 are located in `pop_data/SWE` locally (see scripts for dir details). 

Raw data (Population Counts, 100m resolution) are downloaded from [WorldPop Hub's website](https://hub.worldpop.org/geodata/listing?id=135). Datasets from 2016 to 2025 are separately downloaded and then placed at the location above.

WorldPop datasets are licensed under the Creative Commons Attribution 4.0 International License.


## Natura2000 (conservation)
For GPKG data, it was used for 2018-2025(2024 replicated)
For 2016 and 2017, Shapefile is the original shape, which is then converted into gpkg by QGIS MANUALLY.

This is converted by 
1. using QGIS to load the shape file (.shp) 
2. Click right to the layer in the browser, Export layer -> To file
3. Format is GeoPackage
4. Save, choose a proper name, the chosen one just like other N2k gpkg files "Natura2000_end20XX"
