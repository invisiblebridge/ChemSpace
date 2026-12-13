"""Build aromatics_candidates.csv from literature values; check element/charge balance."""
import csv, math, re, sys

OUT = sys.argv[1]

# ---------------- references ----------------
R = {
 'MCG': ('10.1126/science.abb7535', 'McGuire et al. 2021, Science 371, 1265 (network file: Byrne et al. 2024 Zenodo 10.5281/zenodo.13257329)'),
 'BUR': ('10.3847/2041-8213/abfd3a', 'Burkhardt et al. 2021, ApJL 913, L18, Table A1'),
 'PAR': ('10.1073/pnas.1113827108', 'Parker et al. 2012, PNAS 109, 53'),
 'KAI': ('10.1021/jp301775z', 'Kaiser et al. 2012, J. Phys. Chem. A 116, 4248'),
 'YAN': ('10.1021/jacs.5c15459', 'Yang et al. 2025, JACS 147, 47359'),
 'SIT': ('10.3847/2041-8213/ac92f4', 'Sita et al. 2022, ApJL 938, L12'),
 'JON': ('10.1073/pnas.1012468108', 'Jones et al. 2011, PNAS 108, 452 (rate from Byrne et al. 2024 Zenodo network)'),
 'MCC': ('10.1038/s41550-020-01213-y', 'McCarthy et al. 2021, Nat. Astron. 5, 176 (rate from Byrne et al. 2024 Zenodo network)'),
 'BY23': ('10.3847/1538-4357/acf863', 'Byrne et al. 2023, ApJ 957, 88'),
 'KIDA': ('10.5281/zenodo.13257329', 'KIDA kida.uva.2014 entry as distributed in Byrne et al. 2024 Zenodo network (BATMAN dev. branch)'),
 'R22': ('10.1051/0004-6361/202346908', 'Millar et al. 2024, A&A 682, A109 (UMIST RATE22) - analogue only'),
}

# masses (amu)
M = {'H+': 1.0073, 'H3+': 3.0235, 'He+': 4.0026, 'C+': 12.000, 'HCO+': 29.018, 'H3O+': 19.023,
     'C9H8': 116.16, 'C10H8': 128.17, 'C10H7CN': 153.18, 'C9H7CN': 141.17}
def mu(ion, neu):
    return M[ion]*M[neu]/(M[ion]+M[neu])
def scale(kref, ionref, ion, neu):
    """Langevin k ~ mu^-1/2 at fixed polarisability."""
    return kref*math.sqrt(mu(ionref, neu)/mu(ion, neu))
def su_ches_10K(kL, x):
    """KIDA ionpol1: k = kL*(0.62 + 0.4767 x sqrt(300/T)); return k(10 K)."""
    return kL*(0.62 + 0.4767*x*math.sqrt(300.0/10.0))
def to_umist_alpha(k10):
    """alpha such that alpha*(T/300)^-0.5 == k10 at 10 K."""
    return k10*math.sqrt(10.0/300.0)

rows = []
def add(rtype, r1, r2, prods, a, b, g, tmin, tmax, st, uf, ref, notes):
    prods = list(prods) + ['']*(4-len(prods))
    doi, refs = R[ref]
    rows.append([rtype, r1, r2] + prods[:4] + [f'{a:.3e}', f'{b:.2f}', f'{g:.1f}', tmin, tmax, st, uf, doi, refs, notes])

SC_NOTE = ('KIDA ionpol1 (Su-Chesnavich, Woon & Herbst 2009) k=kL*(0.62+0.4767*x*sqrt(300/T)) with kL={kL:.3e}, x={x}; '
           'converted to alpha*(T/300)^-0.5 exact at 10 K (k10={k10:.2e}); overestimates k above ~50 K')

# ======================= FORMATION ROUTES =======================
add('NN','C6H5','CH2CHCCH',['C10H8','H'],2.5e-10,0,0,10,300,'C',3,'PAR',
    'HAVA route; VTST/RRKM zero-pressure k (Parker 2012) as adopted by McGuire 2021; Mebel, Landera & Kaiser 2017 (10.1021/acs.jpca.6b09735) find radiative stabilisation may compete at 60 K')
add('NN','C6H5','CH2CHCHCH2',['C10H10','H'],3.0e-10,0,0,10,300,'C',3,'KAI',
    'C10H10 = 1,4-dihydronaphthalene; k ~ gas-kinetic per Kaiser 2012 calcs, value as used in McGuire 2021 network')
add('NN','C10H10','H',['C10H9','H2'],3.0e-10,0,0,10,300,'L',10,'MCG',
    'McGuire 2021 network; network comment cites private comm. (L. Hornekaer) that H abstraction is barrierless; McGuire text cites Jensen et al. 2019. Weakly supported')
add('NN','C10H9','H',['C10H8','H2'],3.0e-10,0,0,10,300,'L',10,'MCG','as previous; C10H9 is the neutral hydronaphthyl radical (not C10H9+)')
add('NN','CN','C10H8',['1-C10H7CN','H'],1.5e-10,0,0,10,300,'L',3,'MCG',
    'Estimated in source via IE-EA<8.75 eV criterion (Smith et al. 2006 10.1039/b600721j); not measured. CN+C6H6 measured 4.5-5.4e-10 (Cooke 2020) suggests this may be low')
add('NN','CN','C10H8',['2-C10H7CN','H'],1.5e-10,0,0,10,300,'L',3,'MCG','as previous (equal branching to 1- and 2-isomers assumed in source)')
add('NN','C6H5','HCCCHCHCN',['1-C10H7CN','H'],3.0e-10,0,0,10,300,'L',10,'MCG',
    'HAVA analogue to 1-CNN (McGuire 2021 appendix; network species C4H3CN = cyanovinylacetylene); mapped to UMIST HCCCHCHCN - isomer mapping is ours; McGuire found contribution small')
add('NN','CH','c-C9H8',['C10H8','H'],1.0e-10,0,0,10,300,'L',3,'BUR','Burkhardt Table A1 rxn 6 (ring expansion; ref. Doddipatla 2021 average)')
add('NN','C','c-C9H8',['C10H7','H'],1.0e-10,0,0,10,300,'L',3,'BUR',
    'Burkhardt Table A1 rxn 4; barrierless 1-/2-naphthyl formation confirmed by crossed beams + theory (Yang et al. 2025 JACS 10.1021/jacs.5c15459); isomers lumped as C10H7')
add('NN','CN','c-C9H8',['c-C9H7CN','H'],1.0e-10,0,0,10,300,'L',3,'BUR',
    'Burkhardt Table A1 rxn 5; Sita 2022 PES: all CN additions barrierless, 2-adduct most stable; c-C9H7CN lumps isomers (only 2-cyanoindene detected)')

# ---- benzene / C6 ring routes missing from RATE22 ----
add('NN','C2H','CH2CHCHCH2',['C6H6','H'],1.2e-10,0,0,10,300,'L',3,'JON',
    'Product per Jones 2011 crossed beams; k from GOTHAM/BATMAN network. Lockyear et al. 2015 (10.1016/j.ijms.2014.08.025) find fulvene dominant at 298 K - benzene BR uncertain')
add('NN','CH','C5H6',['C6H6','H'],2.7e-10,0,0,10,300,'L',3,'MCC','exothermic per McCarthy 2021; rate from Byrne 2024 network (original kinetic source not given)')
add('NN','CH2CCH','CH2CCH',['C6H5','H'],4.0e-11,0,0,10,300,'L',3,'BY23',
    'Room-T high-pressure-limit measurement adopted by Byrne 2023; products C6H5+H per Miller & Klippenstein 2003. RATE22 row 8043 has same channel valid only 1080-1550 K')
add('IN','C3H3+','CH3CCH',['C6H5+','H2'],6.81e-10,-0.5,0,10,300,'L',3,'KIDA','KIDA c-C3H3+ + CH3CCH; RATE22 C3H3+ assumed cyclic. Loison et al. 2026 A&A 709 A255 identify C3H3+ + C3H4 as key (their values not accessed)')
add('IN','H2CCCH+','CH3CCH',['C6H5+','H2'],6.81e-10,-0.5,0,10,300,'L',3,'KIDA','KIDA l-C3H3+ + CH3CCH; RATE22 H2CCCH+ = linear C3H3+')

# ======================= NAPHTHALENE C10H8 =======================
mcg_naph = {'H3+':7.479e-9,'He+':9.124e-9,'H+':1.285e-8,'C+':3.866e-9,'HCO+':2.563e-9}
k_h3o = scale(mcg_naph['HCO+'],'HCO+','H3O+','C10H8')
PT = 'proton transfer to C10H9+ by analogy with RATE22 C6H5CN/C6H6 channels (McGuire network instead fragments to C6H5+); naphthalene PA 803 kJ/mol'
add('IN','H3+','C10H8',['C10H9+','H2'],mcg_naph['H3+'],0,0,10,300,'E',10,'MCG','total k (Langevin) from McGuire 2021 network; '+PT)
add('IN','HCO+','C10H8',['C10H9+','CO'],mcg_naph['HCO+'],0,0,10,300,'E',10,'MCG','total k from McGuire 2021 network; '+PT)
add('IN','H3O+','C10H8',['C10H9+','H2O'],k_h3o,0,0,10,300,'E',10,'MCG','Langevin: McGuire HCO+ value scaled by sqrt(mu_HCO+/mu_H3O+); '+PT)
add('IN','H+','C10H8',['C6H5+','C2H','C2H3'],mcg_naph['H+'],0,0,10,300,'L',3,'MCG','McGuire 2021 network (Langevin; products as in source)')
add('IN','He+','C10H8',['C6H5+','C4H3','He'],mcg_naph['He+'],0,0,10,300,'L',3,'MCG','McGuire 2021 network')
add('IN','C+','C10H8',['C6H5+','C4H3','C'],mcg_naph['C+'],0,0,10,300,'L',3,'MCG','McGuire 2021 network')
add('CR','C10H8','CRPHOT',['C10H7','H'],1.3e-17,0,1470.0,10,41000,'E',10,'R22','analogue of RATE22 C6H6 -> C6H5 + H (gamma 1470); no naphthalene CR-photon calc found')
add('DR','C10H9+','e-',['C10H8','H'],5.0e-7,-0.5,0,10,300,'E',10,'R22','analogue of RATE22 C6H7+ -> C6H6 + H (5e-7); no measurement for protonated naphthalene found')

# ======================= NAPHTHYL C10H7 and C10H8+ =======================
add('IN','H3+','C10H7',['C10H8+','H2'],2.0e-9,0,0,10,300,'E',10,'R22','analogue of RATE22 H3+ + C6H5 -> C6H6+ (itself E)')
add('IN','HCO+','C10H7',['C10H8+','CO'],1.0e-9,0,0,10,300,'E',10,'R22','analogue of RATE22 HCO+ + C6H5')
add('IN','H3O+','C10H7',['C10H8+','H2O'],1.0e-9,0,0,10,300,'E',10,'R22','analogue of RATE22 H3O+ + C6H5')
add('IN','He+','C10H7',['C10H5+','H2','He'],2.0e-9,0,0,10,300,'E',10,'R22','analogue of RATE22 He+ + C6H5 -> C6H3+ + H2 + He')
add('CR','C10H7','CRPHOT',['C6H5','C4H2'],1.3e-17,0,750.0,10,41000,'E',10,'R22','gamma from RATE22 C6H5 CRPHOT (750); product channel assumed (avoids C10H6) - no literature')
add('DR','C10H8+','e-',['C10H7','H'],3.0e-7,-0.5,0,10,300,'E',10,'R22','total of RATE22 C6H6+ DR channels (2x1.5e-7) put into one channel')

# ======================= C10H10, C10H9 (McGuire network) =======================
for ion, prods, k in [('H3+',['C6H5+','C2H4','C2H4'],7.223e-9),('H+',['C6H5+','C2H4','C2H2'],1.241e-8),
                      ('He+',['C6H5+','C2H4','C2H','He'],6.279e-9),('C+',['C6H5+','C2H4','C3H'],3.732e-9),
                      ('HCO+',['C6H5+','C2H4','C2H2','CO'],2.540e-9)]:
    add('IN',ion,'C10H10',prods,k,0,0,10,300,'L',3,'MCG','McGuire 2021 network (products as in source; l-C3H -> UMIST C3H)')
add('CR','C10H10','CRPHOT',['C10H9','H'],1.3e-17,0,1470.0,10,41000,'E',10,'R22','analogue of RATE22 C6H6 CRPHOT gamma')
for ion, prods, k in [('H3+',['C6H5+','C2H3','C2H4'],7.224e-9),('H+',['C6H5+','C2H3','C2H2'],1.241e-8),
                      ('He+',['C6H5+','C2H3','C2H','He'],6.280e-9),('C+',['C6H5+','C2H3','C3H'],3.733e-9),
                      ('HCO+',['C6H5+','C2H4','C2H','CO'],2.542e-9)]:
    add('IN',ion,'C10H9',prods,k,0,0,10,300,'L',3,'MCG','McGuire 2021 network (products as in source)')
add('CR','C10H9','CRPHOT',['C10H8','H'],1.3e-17,0,1470.0,10,41000,'E',10,'R22','analogue of RATE22 C6H6 CRPHOT gamma')

# ======================= CYANONAPHTHALENES =======================
cnn_kL = {'H3+':7.83e-9,'He+':9.56e-9,'H+':1.347e-8,'C+':4.026e-9,'HCO+':2.720e-9}
cnn_kL['H3O+'] = scale(cnn_kL['HCO+'],'HCO+','H3O+','C10H7CN')
for iso, x, name in [('1',3.614,'C10CNH7'),('2',4.046,'C10H7CN')]:
    sp = f'{iso}-C10H7CN'; ion = f'{iso}-C10H7CNH+'
    iso_note = f'McGuire network species {name} (x={x}; isomer assignment from dipole ratio, McGuire 2021 App. C.3)'
    def k(i):
        k10 = su_ches_10K(cnn_kL[i], x); return to_umist_alpha(k10), SC_NOTE.format(kL=cnn_kL[i], x=x, k10=k10)
    for i, other in [('H3+','H2'),('HCO+','CO')]:
        a, n = k(i)
        add('IN',i,sp,[ion,other],a,-0.5,0,10,300,'E',10,'MCG',n+'; kL from McGuire network; products = proton transfer by analogy with RATE22 C6H5CN; '+iso_note)
    a, n = k('H3O+')
    add('IN','H3O+',sp,[ion,'H2O'],a,-0.5,0,10,300,'E',10,'MCG',n+'; kL = McGuire HCO+ kL scaled by sqrt(mu_HCO+/mu_H3O+); proton transfer by RATE22 analogy')
    a, n = k('H+');  add('IN','H+',sp,['C6H5+','HCN','C4H2'],a,-0.5,0,10,300,'L',3,'MCG',n+'; '+iso_note)
    a, n = k('He+'); add('IN','He+',sp,['C6H5+','CN','C4H2','He'],a,-0.5,0,10,300,'L',3,'MCG',n+'; '+iso_note)
    a, n = k('C+');  add('IN','C+',sp,['C6H5+','C2N','C4H2'],a,-0.5,0,10,300,'L',3,'MCG',n+'; CCN -> UMIST C2N; '+iso_note)
    add('CR',sp,'CRPHOT',['C10H7','CN'],1.3e-17,0,3000.0,10,41000,'E',10,'R22','analogue of RATE22 C6H5CN CRPHOT (gamma 3000, itself E)')
    add('DR',ion,'e-',[sp,'H'],1.5e-7,-0.5,0,10,300,'E',10,'R22','analogue of RATE22 C6H5CNH+ DR (1.5e-7 per channel)')
    add('DR',ion,'e-',['C10H7','HCN'],1.5e-7,-0.5,0,10,300,'E',10,'R22','analogue of RATE22 C6H5CNH+ -> C6H5 + HCN')

# ======================= INDENE c-C9H8 =======================
xI = 0.66
def ind(kL, br):
    k10 = su_ches_10K(kL, xI); return to_umist_alpha(k10*br), SC_NOTE.format(kL=kL, x=xI, k10=k10)+f'; branching {br}'
a,n = ind(4.5e-9,0.66); add('IN','He+','c-C9H8',['C6H5+','CH2CCH','He'],a,-0.5,0,10,300,'L',3,'BUR',n+' (two source branches CH2CCH + CCCH3 merged; CCCH3 not in RATE22)')
a,n = ind(4.5e-9,0.33); add('IN','He+','c-C9H8',['C5H5+','C4H3','He'],a,-0.5,0,10,300,'L',3,'BUR',n)
a,n = ind(2.6e-9,0.50); add('IN','C+','c-C9H8',['C6H5+','CH2CCH','C'],a,-0.5,0,10,300,'L',3,'BUR',n+' (CH2CCH + CCCH3 branches merged)')
a,n = ind(2.6e-9,0.25); add('IN','C+','c-C9H8',['C6H5+','C4H2','H'],a,-0.5,0,10,300,'L',3,'BUR',n)
a,n = ind(2.6e-9,0.25); add('IN','C+','c-C9H8',['C5H5+','C4H3','C'],a,-0.5,0,10,300,'L',3,'BUR',n)
for ion, prods, label in [('H+',['C6H5+','CH2CCH','H'],'fragmentation analogous to He+ channel'),
                          ('H3+',['C9H9+','H2'],'proton transfer (Burkhardt omitted H3+/HCO+/H3O+ because protonated indene reforms indene on DR)'),
                          ('HCO+',['C9H9+','CO'],'proton transfer'),('H3O+',['C9H9+','H2O'],'proton transfer')]:
    kL = scale(4.5e-9,'He+',ion,'C9H8')
    k10 = su_ches_10K(kL, xI)
    add('IN',ion,'c-C9H8',prods,to_umist_alpha(k10),-0.5,0,10,300,'E',10,'BUR',
        SC_NOTE.format(kL=kL,x=xI,k10=k10)+'; kL = Burkhardt He+ kL scaled by sqrt(mu_He+/mu_ion) (Langevin); '+label)
add('CR','c-C9H8','CRPHOT',['c-C9H7','H'],1.3e-17,0,1470.0,10,41000,'E',10,'R22','analogue of RATE22 C6H6 -> C6H5 + H')
add('DR','C9H9+','e-',['c-C9H8','H'],5.0e-7,-0.5,0,10,300,'E',10,'R22','analogue of RATE22 C6H7+ -> C6H6 + H')

# ======================= INDENYL c-C9H7 and C9H8+ =======================
add('IN','H3+','c-C9H7',['C9H8+','H2'],2.0e-9,0,0,10,300,'E',10,'R22','analogue of RATE22 H3+ + C6H5')
add('IN','HCO+','c-C9H7',['C9H8+','CO'],1.0e-9,0,0,10,300,'E',10,'R22','analogue of RATE22 HCO+ + C6H5')
add('IN','H3O+','c-C9H7',['C9H8+','H2O'],1.0e-9,0,0,10,300,'E',10,'R22','analogue of RATE22 H3O+ + C6H5')
add('IN','He+','c-C9H7',['C9H5+','H2','He'],2.0e-9,0,0,10,300,'E',10,'R22','analogue of RATE22 He+ + C6H5')
add('CR','c-C9H7','CRPHOT',['C6H5','C3H2'],1.3e-17,0,750.0,10,41000,'E',10,'R22','gamma from RATE22 C6H5 CRPHOT; product channel assumed - no literature')
add('DR','C9H8+','e-',['c-C9H7','H'],3.0e-7,-0.5,0,10,300,'E',10,'R22','total of RATE22 C6H6+ DR channels in one channel')

# ======================= CYANOINDENE c-C9H7CN =======================
xC = 3.9
ci_kL = {'H3+':5.6e-9,'He+':4.8e-9,'H+':9.6e-9,'C+':2.8e-9,'HCO+':1.8e-9}
ci_kL['H3O+'] = scale(ci_kL['HCO+'],'HCO+','H3O+','C9H7CN')
def ci(i, br=1.0):
    k10 = su_ches_10K(ci_kL[i], xC); return to_umist_alpha(k10*br), SC_NOTE.format(kL=ci_kL[i], x=xC, k10=k10)+(f'; branching {br}' if br!=1 else '')
for i, other in [('H3+','H2'),('HCO+','CO'),('H3O+','H2O')]:
    a,n = ci(i)
    extra = 'kL = Burkhardt HCO+ kL scaled by sqrt(mu_HCO+/mu_H3O+)' if i=='H3O+' else 'total kL from Burkhardt Table A1 (source fragments to C6H5+/C5H5+)'
    add('IN',i,'c-C9H7CN',['c-C9H7CNH+',other],a,-0.5,0,10,300,'E',10,'BUR',n+'; '+extra+'; products = proton transfer by RATE22 C6H5CN analogy')
for prods, br, extra in [(['C6H5+','H2CCC','HCN'],0.2,'l-C3H2 -> UMIST H2CCC'),(['C6H5+','CH2CCH','CN'],0.4,'CH2CCH + CCCH3 branches merged'),
                         (['C5H5+','C4H2','HCN'],0.2,''),(['C5H5+','C4H3','CN'],0.2,'')]:
    a,n = ci('H+',br); add('IN','H+','c-C9H7CN',prods,a,-0.5,0,10,300,'L',3,'BUR',n+('; '+extra if extra else ''))
for prods, br in [(['C6H5+','H2CCC','CN','He'],0.5),(['C5H5+','C4H2','CN','He'],0.5)]:
    a,n = ci('He+',br); add('IN','He+','c-C9H7CN',prods,a,-0.5,0,10,300,'L',3,'BUR',n)
for prods in [['C6H5+','H2CCC','C2N'],['C6H5+','C4H2','CN'],['C5H5+','C4H2','C2N'],['C5H5+','C5H2','CN']]:
    a,n = ci('C+',0.25); add('IN','C+','c-C9H7CN',prods,a,-0.5,0,10,300,'L',3,'BUR',n+'; CCN -> C2N')
add('CR','c-C9H7CN','CRPHOT',['c-C9H7','CN'],1.3e-17,0,3000.0,10,41000,'E',10,'R22','analogue of RATE22 C6H5CN CRPHOT')
add('DR','c-C9H7CNH+','e-',['c-C9H7CN','H'],1.5e-7,-0.5,0,10,300,'E',10,'R22','analogue of RATE22 C6H5CNH+ DR')
add('DR','c-C9H7CNH+','e-',['c-C9H7','HCN'],1.5e-7,-0.5,0,10,300,'E',10,'R22','analogue of RATE22 C6H5CNH+ -> C6H5 + HCN')

# ---------------- balance check ----------------
def parse(sp):
    if sp in ('', 'CRPHOT', 'PHOTON'): return {}, 0
    if sp == 'e-': return {}, -1
    s = re.sub(r'^(c-|l-|[0-9]-)', '', sp)
    ch = 0
    while s and s[-1] in '+-':
        ch += 1 if s[-1] == '+' else -1; s = s[:-1]
    el = {}
    for e, n in re.findall(r'(He|C|H|N|O)(\d*)', s):
        el[e] = el.get(e, 0) + (int(n) if n else 1)
    if ''.join(e+n for e, n in re.findall(r'(He|C|H|N|O)(\d*)', s)) != s:
        raise ValueError('unparsed '+sp)
    return el, ch
def tot(lst):
    el, ch = {}, 0
    for sp in lst:
        e, c = parse(sp); ch += c
        for k, v in e.items(): el[k] = el.get(k, 0) + v
    return el, ch
bad = 0
for i, r in enumerate(rows, 1):
    lhs = tot([r[1], r[2]]); rhs = tot(r[3:7])
    if lhs != rhs:
        bad += 1; print('UNBALANCED', i, r[:7], lhs, rhs)
print('rows', len(rows), 'unbalanced', bad)

hdr = 'reaction_id,rtype,reactant1,reactant2,product1,product2,product3,product4,alpha,beta,gamma,tmin,tmax,source_type,uncertainty_factor,doi,reference,notes'.split(',')
with open(OUT, 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f); w.writerow(hdr)
    for i, r in enumerate(rows, 1):
        w.writerow([f'AROM{i:03d}'] + r)
from collections import Counter
print(Counter(r[12] for r in rows))
print(Counter(r[0] for r in rows))
