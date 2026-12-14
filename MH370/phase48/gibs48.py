"""Only published NASA WMTS display products and the associated colour table."""
from eodms import *
def urls():
    for day in (6,7,8):
        for y,x in [(19,60),(18,60)]:
            if day==7 and y==18:continue
            yield f'B31_{day}_{y}_{x}',GIBS+f'wmts/epsg4326/best/MODIS_Aqua_Brightness_Temp_Band31_Night/default/2014-03-{day:02d}/1km/6/{y}/{x}.png'
if __name__=='__main__':a.harvest(dict(urls()),'b31',sys.argv[1:])
