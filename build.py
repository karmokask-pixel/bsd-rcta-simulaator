# Ehitab index.html: lisab sim/sim-core.js koodi lehe malli sim/page.html sisse
# Kasutus: python3 build.py
fonts = ('<link rel="preconnect" href="https://fonts.googleapis.com"><link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>\n'
         '<link href="https://fonts.googleapis.com/css2?family=Geist:wght@400;500;600&family=Geist+Mono:wght@400;500&display=swap" rel="stylesheet">\n')
s = open('sim/page.html', encoding='utf-8').read().replace(fonts, '')
s = s.replace('font:16px/1.5 Geist,system-ui,sans-serif', 'font:16px/1.5 system-ui,-apple-system,"Segoe UI",Roboto,Arial,sans-serif')
s = s.replace('/*SIMCORE*/', open('sim/sim-core.js', encoding='utf-8').read())
s = s.replace('/*SPRITES*/', open('sim/sprites.js', encoding='utf-8').read())
open('index.html', 'w', encoding='utf-8').write(s)
print('index.html uuendatud')
