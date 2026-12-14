"""Inspection strips. Retain only tabulated measurements and paraphrased limitations in git."""
from headers85 import *
def notes():
    p=pd.read_csv(P/'headers.csv')
    with fitz.open(C/'gp.pdf') as doc:
        for i in range(0,len(p),15):
            im=Image.new('RGB',(1110,1880),'#eeeeee')
            for j in range(i,min(i+15,len(p))):
                k=p.iloc[j];page=doc[int(k.page)-1]
                x=0;y=(j-i)*125
                a=crop(page,(45,548,593,611),1.86);im.paste(a,(x+66,y))
                ImageDraw.Draw(im).text((x+8,y+15),str(k.gp),fill='black',font_size=23)
            im.save(C/f'note{i}.png')
if __name__=='__main__':notes()
