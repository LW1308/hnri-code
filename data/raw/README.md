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

## OpenStreetMap (OSM, Road)
OSM data is not provided here in the repository due to its large size.
The data(.pbf) is located in `raw/road_data` locally. In the manuscript road data version used is `sweden-260304.osm.pbf` downloaded from [Geofabrik](https://download.geofabrik.de/europe/sweden/#) as raw data source for road covariate.

OpenStreetMap data is licensed under Open Data Commons Open Database License. One can read the details on [OpenStreetMap Copyright and License](https://www.openstreetmap.org/copyright).

## Natura2000 (Conservation)
Natura2000 data is not provided here in the repository due to the large size. 
The data used (.gpkg) are located in `conservation_data/natura2000_updated/` in their folders accordingly (Natura2000_end20xx_gpkg). The detail can be seen in scripts. 

The source of Natura2000 is European Commission, European Environment Agency (EEA). [EEA standard re-use policy](https://www.eea.europa.eu/legal/copyright):unless otherwise indicated, re-use of content on the EEA website for commercial or non-commercial purposes is permitted free of charge.

### How to obtain Natura2000 data
Data used for aggregation is (.gpkg), however, on the data source website ***DISRUPTION NOW***, only 2018-2024 are available. The detail is:

For GPKG data, it was used for 2018-2025(2024 replicated)
For 2016 and 2017, Shapefile is the original shape, which is then converted into gpkg by QGIS MANUALLY.

This is converted by 
1. using QGIS to load the shape file (.shp) 
2. Click right to the layer in the browser, Export layer -> To file
3. Format is GeoPackage
4. Save, choose a proper name, the chosen one just like other N2k gpkg files "Natura2000_end20XX"

## HydroLAKES (Lakes)
Due to its large size, HydroLAKES v1.0 is not provided here in the repository.
The data used(.zip) is located directly in `raw/`. Lake polygons (including all attributes) in *geodatabase* format is used. To get the data and its license(CC-BY 4.0), visit [HydroLAKES](https://www.hydrosheds.org/products/hydrolakes).

## Land and Sweden (Others)
The land mask of Sweden is created by *land on earth ∩ Boundary of Sweden*. The detail is in the script 0002. They are introduced through r packages.
### Sweden
The administrative boundary of Sweden was obtained by `geodata::gadm(country = "SWE", level = 0, path = tempdir())`. According to [GADM's license page](https://gadm.org/license.html), redistribution of their data is not allowed.
### Land 
The earth land shape was obtained by `rnaturalearth::ne_download(scale = 10, type = "land", category = "physical", returnclass = "sf")`. The data source is [Nature Earth](https://www.naturalearthdata.com/), and the map data are in the public domain. 



