Sofar Spotter
*************

Currently only Sofar Spotters (not Smart Moorings) are supported.

The data downloaded from the SD card need to be processed using `Sofar SD Parser <https://github.com/sofarocean/spotter-sd-parser>`_ before they can be used with stglib. 

First, use the Sofar SD Parser to convert the raw .csv files from the SD card to the processed .csv files. Then, use :doc:`runots.py </runots>` to process using the two :doc:`configuration files </config>`.
