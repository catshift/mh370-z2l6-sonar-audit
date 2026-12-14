"""Compare adjacent date labels in the public GIBS layers with the WB M15 cloud field."""
from archive108 import *
G='https://gibs.earthdata.nasa.gov/'
def gibs():
    for code,col in [('i5','Brightness_Temp_BandI5'),('sst','Sea_Surface_Temperature')]:
        yield 'key_'+code,G+'colormaps/v1.3/VIIRS_'+col+'.xml'
    for day in (6,7,8):
        for code,layer,level,tiles in [
            ('i5','Brightness_Temp_BandI5_Night','250m/8',[(y,x) for x in (242,243,244) for y in (74,75,76)]),
            ('sst','L2_Sea_Surface_Temp_Night','1km/6',[(y,60) for y in (18,19)]),
            ('dnb','DayNightBand','1km/6',[(y,60) for y in (18,19)])]:
            for y,x in tiles:
                yield f'{code}_{day}_{y}_{x}',G+f'wmts/epsg4326/best/VIIRS_SNPP_{layer}/default/2014-03-{day:02d}/{level}/{y}/{x}.png'
if __name__=='__main__':a.harvest(dict(gibs()),'gibs',sys.argv[1:])
