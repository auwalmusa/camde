"""CAMDE: Critical Assessment of Magnetic Depth Estimation.

core         geomagnetic field, survey geometry and forward modelling shared by every model
gridding     minimum-curvature gridding and the realistic processing pipeline
baselines    the baseline depth-estimation methods (windowed Euler deconvolution, SPI)
scoring      the marking rule, used by every scoring script and by the camde command
submissions  the camde command's scorer: the depths of any method, from CSV files
itakpe       case one, CAMDE-Itakpe: the model generators M1 to M5, the surveys and the case metadata
"""
__version__ = "0.1.0"
