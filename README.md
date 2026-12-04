# Pimenurga jälgimise ja ristuva liikluse hoiatus- ja sekkumissüsteemi simulaator

Tallinna Tehnikakõrgkool, Auto integreeritud süsteemid (TAT439), grupitöö 2026.
Autorid: Romario Voksepp, Karl-Reedik Mändar, Karmo Kask. Juhendaja: Henri Vennikas.

Simulatsioonimudel kirjeldab sõiduauto kahe tagumise nurgaradariga BSD/RCTA süsteemi:
radari mõõtemudel (SNR, Swerling-1 tuvastus, mõõtemüra, varjestus, blokeering) → rühmitus →
Kalmani filtriga jälgimine → olekumasin ja funktsiooniloogika (pimenurk, lähenev sõiduk, RCTA) →
sekkumine (EPS/ESP, RCTB) ja diagnostika.

## Kasutamine

**Ava simulaator brauseris:** https://raw.githack.com/karmokask-pixel/bsd-rcta-simulaator/31cb5edf559ccadcf38b07c7f51e4c90fd9f79ac/index.html

**Interaktiivne simulaator:** ava `index.html` brauseris (internetti pole vaja).
Vali stsenaarium TC01–TC20 või vaba sõit (nooleklahvid, Q/E suunatuli, parklas ↓ tagurdus).
Lehe lõpus olev katsepink käivitab kõik katsed tarkvaraversioonidega v1 ja v2.

**Katsepink käsurealt** (Node.js 18+):

```sh
node sim/run-tests.js 100 2    # 100 kordust katse kohta, tarkvara v2 (1 = v1) -> tulemused/results_v2.json
node sim/experiments.js        # parameetrilised katsed -> tulemused/experiments.json
cd sim && python3 plots.py     # graafikud (matplotlib)
```

Pärast `sim/sim-core.js` või `sim/page.html` muutmist käivita `python3 build.py`, et `index.html` uuendada.

## Failid

| Fail | Sisu |
|---|---|
| `index.html` | valmis simulaator |
| `sim/sim-core.js` | mudel, parameetrid ja katsestsenaariumid |
| `sim/page.html` | simulaatori lehe mall |
| `sim/run-tests.js` | Monte Carlo katsepink |
| `sim/experiments.js` | lisakatsed (CVW, varjestus, tuvastustõenäosus) |
| `sim/plots.py` | graafikud |
| `tulemused/` | aruandes kasutatud katsetulemused |
| `aruanne/` | grupitöö aruanne TTK kirjalike tööde juhendi järgi (`Grupitoo_aruanne_BSD_RCTA_TTK.pdf`, `aruanne_ttk.tex`) ja kahe veeruga versioon; kompileerimine `latexmk -xelatex` |
