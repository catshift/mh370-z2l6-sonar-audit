"""Local inspection of printed coordinate headers in the public report. Not distributed."""
from get85 import *
from PIL import Image,ImageDraw
def crop(pg,rect,scale):
    p=pg.get_pixmap(clip=fitz.Rect(rect),matrix=fitz.Matrix(scale,scale),alpha=False)
    return Image.frombytes('RGB',(p.width,p.height),p.samples)
def make():
    with fitz.open(C/'gp.pdf') as doc:
        for i in range(0,len(doc),24):
            im=Image.new('RGB',(1030,1850),'#e7eeee')
            for j in range(i,min(i+24,len(doc))):
                p=doc[j];x=(j-i)//12*515;y=(j-i)%12*154
                for r,rect in enumerate([(118,95,405,133),(118,169,405,215)]):
                    a=crop(p,rect,1.6);im.paste(a,(x+46,y+62*r))
                ImageDraw.Draw(im).text((x+5,y+15),str(j+1),fill='black',font_size=20)
            im.save(C/f'crop{i}.png')
if __name__=='__main__':make()
