# Vegetation Temperature Analysis 

A. Vegetation and Temperature Data

Imagery for Normalized Difference Vegetation Index (NDVI) and Surface Temperature analysis were compiled from the USGS Landsat 8 and 9 and Operational Land Imager (OLI) and Thermal Infrared Sensor (TIRS), Level 2, Collection 2, Tier 1 data using Google Earth Engine.  For all image dates from each sensor platform between May and October, a maximum composite was generated using all available pixels not masked by shadows or clouds, to yield an annual image for each year from 2013 to 2023, representing the maximum vegetative vigor and surface temperature during the morning overpass of Landsat 8 or 9.  For years 2013-2021, the vegetation and temperature composites were based on the 16-day revisit interval of Landsat 8. For years 2022 and 2023, composites were calculated with the 8-day revisit interval of both Landsat 8 and 9. 


B. Water Data

Distance to water was calculated with reference to the U.S. Geological Survey, 2019, National Hydrography Dataset Area and Line features (ver. USGS National Hydrography Dataset Best Resolution (NHD) for Hydrologic Unit (HU) 4 - 2001 (published 20191002)), accessed October 6, 2026 at URL:

https://www.usgs.gov/national-hydrography/access-national-hydrography-products

Distance to water is a raster-based distance calculated with the same 30 m/pixel cell size of the Landsat-based metrics. The mean, median, minimum and maximum of all distance pixel values within a neighborhood polygon were calculated. 


C. Neighborhood Shape Files

Shapefiles for the 158 Philadelphia neighborhoods are available on opendataphilly: 
https://opendataphilly.org/datasets/philadelphia-neighborhoods/


D. Analysis Code

R code for EDA and fitting of cross-sectional models: veg.temp.cross.sectional.analysis.R

R code for EDA and fitting of longitudinal models: veg.temp.longitudinal.spatial.bayesian.R
