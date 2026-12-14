"""Offline functional check using a local Chromium via Playwright. No server or network."""
from playwright.sync_api import sync_playwright
from pathlib import Path
import json,hashlib
from PIL import Image
from io import BytesIO
here=Path(__file__).resolve().parent
cache=here/'.cache';cache.mkdir(exist_ok=True)
expected={'d3-array.min.js':'80aa70d0cd17dabddf6d056494ea17926a45a69da8b7850220aace331bad671d',
'd3-geo.min.js':'23e574f1e8d4716d622bce45356a379b66a277162b145f5f147e4c8daefb73d2'}
for k,v in expected.items():assert hashlib.sha256((here/'vendor'/k).read_bytes()).hexdigest()==v
with sync_playwright() as f:
    b=f.chromium.launch(headless=True)
    for width,h in [(1440,1000),(910,850),(390,820),(320,710)]:
        pg=b.new_page(viewport=dict(width=width,height=h),has_touch=width<500)
        pg.context.set_offline(True)
        errors=[]
        pg.on('pageerror',lambda ex:errors.append(str(ex)))
        pg.on('requestfailed',lambda r:errors.append(r.url))
        pg.goto((here/'index.html').as_uri())
        pg.wait_for_timeout(400)
        assert not errors,errors
        assert pg.locator('#site option').count()==66
        assert pg.evaluate('document.documentElement.scrollWidth <=innerWidth')
        def snap(name):
            pg.wait_for_timeout(180)
            pg.screenshot(path=cache/(str(width)+'-'+name+'.png'),full_page=True)
        snap('main')
        state=len(set(Image.open(BytesIO(pg.locator('#chart').screenshot())).convert('RGB').get_flattened_data()[::181]))
        assert state>160,state
        pg.locator('[data-view=north]').click()
        for item in ['blue','alt','slower','faster']:pg.locator('#'+item).check()
        pg.locator('#site').select_option('weekB')
        assert pg.locator('#cutout').is_hidden()
        assert '60°' in pg.locator('#angle').inner_text()
        snap('north')
        pg.locator('#site').select_option('B0025')
        pg.locator('[data-view=near]').click()
        pg.wait_for_timeout(200)
        assert pg.locator('#cutout').is_visible()
        assert '12.29' in pg.locator('#bars').inner_text()
        assert '133.6 m' in pg.locator('#fact').inner_text()
        snap('close')
        pg.locator('#open').click()
        assert pg.locator('dialog').is_visible()
        pg.locator('#close').click()
        pg.locator('#inc').click();pg.locator('#dec').click()
        pg.locator('[data-view=south]').click()
        pg.locator('#next').click();pg.locator('#prev').click()
        pg.locator('#site').select_option('B0006')
        pg.locator('[data-view=wide]').click()
        pg.locator('#cover').uncheck()
        pg.locator('#h').select_option('lon_40000')
        pg.wait_for_timeout(130)
        assert pg.evaluate('document.documentElement.scrollWidth <= innerWidth')
        assert not errors,errors
        print(width,state,"ok",flush=True)
        pg.close()
    b.close()
