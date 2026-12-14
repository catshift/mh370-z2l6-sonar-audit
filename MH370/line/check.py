"""Browser regression checks against source CSV and every native raster, using a fresh local headless Chromium session."""
from pathlib import Path
import csv,hashlib
from playwright.sync_api import sync_playwright
P=Path(__file__).resolve().parent
def main():
    with (P.parent/'phase82'/'index.csv').open(encoding='utf8') as f:
        expected={r['id']:r for r in csv.DictReader(f)}
    with (P.parent/'phase100'/'cases.csv').open(encoding='utf8') as f:
        clipped={r['id']:r for r in csv.DictReader(f) if r['case']=='axis'}
    with sync_playwright() as p:
        browser=p.chromium.launch(headless=True)
        page=browser.new_page(viewport={'width':1380,'height':950},offline=True)
        errors=[]
        page.on('pageerror',lambda e:errors.append(str(e)))
        page.on('request',lambda req:errors.append(req.url[:100]) if not req.url.startswith(('file:','data:')) else None)
        page.goto((P/'index.html').as_uri())
        page.wait_for_function('ready && g.block===6')
        assert 'Go-0001' in page.locator('#focusname').inner_text()
        page.screenshot(path=str(P/'preview_full.png'))
        seen=[]
        for b in range(1,7):
            page.locator('#blocks button').nth(b-1).click()
            page.wait_for_function('ready && g.block==='+str(b))
            assert page.evaluate("""async ()=>{let x=raw.getImageData(0,0,g.w,g.h).data;
               let y=new Uint8Array(x.length/4);for(let i=0;i<y.length;++i)y[i]=x[4*i];
               return Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',y))).map(n=>n.toString(16).padStart(2,'0')).join('')===g.sha256}""")
            n=page.locator('#sites button').count()
            for j in range(n):
                page.locator('#sites button').nth(j).click()
                name=page.locator('#focusname').inner_text()
                seen.append(name)
                rec=expected[name]
                assert '原值 243' in page.locator('#read').inner_text()
                assert int(rec['block'])==b and rec['first_row'] in page.locator('#info').inner_text()
                page.locator('#locate').click()
                x,y=page.evaluate('[tx+f.xy[0]*s,ty+f.xy[1]*s]')
                page.locator('#plot').click(position={'x':x,'y':y})
                assert page.locator('#focusname').inner_text()==name and '原值 243' in page.locator('#read').inner_text()
                page.locator('#band').check()
                row=clipped[name]
                if int(row['pixels']):
                    assert f"{int(row['pixels']):,}" in page.locator('#info').inner_text()
                    assert f"{float(row['x']):.6f}" in page.locator('#info').inner_text()
                    assert '原值 243' in page.locator('#read').inner_text()
                else:assert '带内无像元' in page.locator('#circle').inner_text()
                page.locator('#band').uncheck()
            page.locator('#reset').click()
            page.locator('#plain').click()
            assert page.locator('#plan').is_disabled()
            assert page.locator('#band').is_disabled()
            page.locator('#plain').click()
            page.locator('#plan').uncheck();page.locator('#plan').check()
            page.locator('#cores').uncheck();page.locator('#cores').check()
        assert len(seen)==len(set(seen))==len(expected)==30
        page.locator('#blocks button').nth(3).click()
        page.wait_for_function('ready && g.block===4')
        page.locator('#band').check()
        page.screenshot(path=str(P/'preview_band.png'))
        for width,height in [(1120,800),(770,1024),(390,844)]:
            page.set_viewport_size({'width':width,'height':height})
            page.evaluate('window.scrollTo(0,0)')
            page.wait_for_function('Math.abs(W-cv.clientWidth)<1')
            assert page.evaluate('document.documentElement.scrollWidth<=innerWidth')
            if width==390:page.screenshot(path=str(P/'preview_phone.png'),full_page=True)
        page.goto((P/'index.html').as_uri()+'#Go-0008')
        page.wait_for_function('ready && g.block===2 && f.id==="Go-0008" && band()')
        page.goto((P/'index.html').as_uri()+'#full-Go-0005')
        page.wait_for_function('ready && g.block===4 && f.id==="Go-0005" && !band()')
        page.goto((P/'index.html').as_uri()+'#Go-0001')
        page.wait_for_function('ready && g.block===6 && f.id==="Go-0001" && band()')
        assert not errors,errors
        print('PASS: 6 image hashes, 30 cores, 26 partial cores, 4 empty, layers, responsive widths and hash navigation')
        browser.close()
if __name__=='__main__':main()
