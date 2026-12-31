# Sources of the numbers

Where each constant in the library comes from. Every number below was read in the linked document, or in the one named after it,
unless the text says otherwise. 1.2.1's value of each is in [conflicts.md](conflicts.md), under *Material values*.

The materials are typical or nominal products at room temperature, for pictures and first estimates. Whoever needs a certain
alloy and temper should make a material of its own certificate with `dravya_material_new`.

## Materials

| Material | Product | E, GPa | ν | Yield, MPa | Tensile, MPa | Density, kg/m³ | Expansion, 1e-6/K |
|---|---|---|---|---|---|---|---|
| steel | ASTM A36, hot-rolled | 200 [1] | 0.3 [2] | 250 [3] | 400 [3] | 7850 [4] | 12 [2] |
| aluminum | 6061-T6 | 68.9 [5] | 0.33 [6] | 276 [5] | 310 [5] | 2700 [5] | 23.6 [5] |
| copper | C11000, annealed, OS050 | 117 [7] | 0.346 [8] | 69 [7] | 221 [7] | 8910 [7] | 16.9 [7] |
| titanium | Ti-6Al-4V, annealed | 113.8 [9] | 0.31 [6] | 880 [9] | 950 [9] | 4430 [9] | 8.6 [9] |
| glass | soda-lime float, annealed | 70 [10] | 0.2 [10] | 45 [10] | 45 [10] | 2500 [10] | 9 [10] |
| rubber | natural, black-filled, 60 IRHD | 0.00445 [11] | 0.4997 [11] | 26 [11] | 26 [11] | 1091 [11] | 120 [12] |
| concrete | plain, C30/37, 28 days | 33 [13] | 0.2 [13] | 2.9 [13] | 2.9 [13] | 2350 [14] | 10 [13] |
| oak | white oak, 12 % moisture, along the grain | 12.3 [15] | 0.369 [15] | 51.3 [15] | 105 [15] | 762 [16] | 4.9 [17] |
| carbon fiber | T300/5208, unidirectional, 70 % fiber | 181 [18] | 0.28 [18] | 1500 [19] | 1500 [19] | 1600 [18] | 0.02 [20] |
| stainless steel | 304, annealed | 200 [21] | 0.29 [22] | 240 [21] | 620 [21] | 7900 [21] | 16.6 [21] |
| gray cast iron | FG 300, in tension | 135 [23] | 0.26 [23] | 195 [23] | 300 [23] | 7250 [23] | 11 [23] |
| brass | C36000, annealed, O61, 25 mm rod | 96.5 [24] | 0.32 | 124 [24] | 338 [24] | 8500 [24] | 20.5 [24] |
| HDPE | PE100, 23 °C, short load | 1.1 [25] | 0.45 [26] | 23 [25] | 33 [27] | 960 [25] | 180 [25] |

What a number means where the column does not say it:

- **Steel**: the strengths are the standard's least ones. The rest are design values.
- **Copper, brass**: yield at 0.5 % extension under load, not at 0.2 % offset. Copper's Poisson's ratio was measured on oxygen-free
  copper; none for C11000 was found.
- **Glass**: both strengths are the characteristic bending strength for a short load. Glass does not yield.
- **Rubber**: both strengths are the tensile strength at break, 560 % longer. E is the slope at small strain.
- **Concrete**: both strengths are the mean tensile strength f_ctm. 1.2.1 had 30 MPa in both, which is the *compressive* strength
  f_ck: as a tensile strength it was ten times too high.
  `dravya_material_compressive_strength` has those 30 MPa. The mean, f_cm, is 38.
- **Oak**: yield is the crushing strength in compression, ultimate the modulus of rupture in bending.
  `dravya_material_compressive_strength` gives the first.
- **Carbon fiber**: brittle, so its yield strength is the ultimate one.
- **Cast iron**: yield is the 0.1 % proof stress. 1.2.1's 276 MPa was no proof stress but 40 ksi, the least *tensile* strength
  that ASTM class 40 is named for. No opened source prints a proof stress for class 40, so the preset is now the neighbouring
  grade FG 300 of IS 210, whose six numbers all stand in one annex. So does its compressive strength, 960 MPa, which
  `dravya_material_compressive_strength` has.
- **HDPE**: ultimate is the stress at break of another PE100 resin.
- **Expansion** is a mean from 20 to 100 °C, but for glass and brass (to 300 °C), cast iron (to 200 °C) and oak (2 to 34 °C).
  For rubber, concrete, carbon fiber and HDPE the sources print no range.

Weak spots, should somebody find a better source:

- **Brass, Poisson's ratio**: no measurement found. 0.32 follows from the sheet's own E and G, 14000 / (2 × 5300) - 1, and is
  uncertain by about 0.05.
- **Rubber, expansion**: from one old handbook, and probably low: unfilled natural rubber is near 210e-6.
- **Oak, expansion**: measured in 1868 on dry oak.
- **Titanium, expansion**: [TIMET](https://www.timet.com/documents/datasheets/alpha-and-beta-alloys/timetal-6-4.pdf) prints
  9.0e-6 for 0 to 100 °C. dravya keeps the 8.6e-6 of the sheet that its other numbers are from.
- **Stainless steel 304, strengths**: typical values differ from mill to mill;
  [Cleveland-Cliffs](https://d1io3yog0oux5.cloudfront.net/_7ce3a04c09e74bf31ff5f89fc888db25/clevelandcliffs/db/1190/10510/file/CLF_ProductData_304-304LSS_052021.pdf)
  has 241 and 586 MPa.

Six numbers that 2.0.0 had for copper and titanium were replaced, by better sources. Copper's were quoted from MakeItFrom (120 GPa, 0.34, 220 MPa), which
could not be opened itself; the Copper Development Association's sheet for the same temper could. Titanium's Poisson's ratio of
0.342 contradicts its own sheet, whose E and G give 0.293; MIL-HDBK-5J and the mill both print 0.31.

[1]: https://enme.umd.edu/~ccfu/ref/a360-16-spec-and-commentary.pdf
[2]: https://www.phd.eng.br/wp-content/uploads/2015/12/en.1993.1.1.2005.pdf
[3]: https://cdn.thepipingmart.com/wp-content/uploads/2022/01/astm-a36-asme-sa36.pdf
[4]: https://www.phd.eng.br/wp-content/uploads/2015/12/en.1993.1.2.2005.pdf
[5]: https://www.aerospacemetals.com/wp-content/uploads/2023/06/Aluminum-6061-T6-6061-T651.pdf
[6]: https://everyspec.com/MIL-HDBK/MIL-HDBK-0001-0099/download.php?spec=MIL_HDBK_5J.139.pdf
[7]: https://alloys.copper.org/alloy/C11000
[8]: https://nvlpubs.nist.gov/nistpubs/Legacy/MONO/nistmonograph177.pdf
[9]: https://www.aerospacemetals.com/wp-content/uploads/2023/07/Titanium-Ti-6Al-4V-Grade-5-Annealed.pdf
[10]: https://www.agc-yourglass.com/sites/default/files/2024-12/TDS_Planibel_1224_EN.pdf
[11]: https://www.eng.buffalo.edu/mceer-reports/06/06-SP07.pdf
[12]: https://everyspec.com/MIL-HDBK/MIL-HDBK-0099-0199/MIL-HDBK-149B_18243/
[13]: https://www.phd.eng.br/wp-content/uploads/2015/12/en.1992.1.1.2004.pdf
[14]: https://site.abece.com.br/wp-content/uploads/2023/09/fib_Bull65_NMG.pdf
[15]: https://research.fs.usda.gov/download/treesearch/62244.pdf
[16]: https://research.fs.usda.gov/download/treesearch/62243.pdf
[17]: https://flore.unifi.it/bitstream/2158/1163235/1/article%20thermal%20expansion.pdf
[18]: https://archive.org/details/DTIC_ADA067544
[19]: https://archive.org/details/DTIC_ADA157710
[20]: https://www.3ds.com/assets/invest/2023-11/abaqus-orthotropic-material-interactions-zero-thermal-expansion-laminates-13.pdf
[21]: https://ncsx.pppl.gov/NCSX_Engineering/Materials/StainlessSteel/302_305data.pdf
[22]: https://nvlpubs.nist.gov/nistpubs/Legacy/IR/nbsir80-1627.pdf
[23]: https://law.resource.org/pub/in/bis/S10/is.210.2009.pdf
[24]: https://alloys.copper.org/alloy/C36000
[25]: https://richkunststoffen.nl/wp-content/uploads/2025/03/AABDB3620F22452588159485B0A533B9-1.pdf
[26]: https://clvr.imiscloud.com/common/Uploaded%20files/1-PPI/Manuals-Design%20Guides/Handbook%20of%20PE%20Pipe/SECOND_EDITION_HANDBOOK_OF_PE_PIPE_2008/Chapter_3__-_Material_Properties/Chapter%203%20-%20Material%20Properties.pdf
[27]: https://www.chemchina.com/Portals/0/UploadFiles/Images/ProductZhInt/202008/da11eeb5-cfa4-4ed8-998c-3550ec454aad.pdf

| | Document | Where in it |
|---|---|---|
| [1] | ANSI/AISC 360-16 | Table B4.1b |
| [2] | EN 1993-1-1:2005 | 3.2.6(1) |
| [3] | ASTM A36/A36M, a copy | Table 2 |
| [4] | EN 1993-1-2:2005 | 3.2.2(1) |
| [5] | Aerospace Specification Metals, 6061-T6 | Aluminum Association's typical values |
| [6] | MIL-HDBK-5J | Tables 3.6.2.0(b1) and 5.4.1.0(b) |
| [7] | Copper Development Association, C11000 | temper OS050 |
| [8] | NIST Monograph 177 | Table 6.9 |
| [9] | Aerospace Specification Metals, Ti-6Al-4V, annealed | |
| [10] | AGC Planibel, clear float glass to EN 572-1 | 3.2 and 3.3 |
| [11] | MCEER-06-SP07, chapter 6, after Lindley | Tables 6-1 and 6-2a |
| [12] | MIL-HDBK-149B | Data Sheet 17 |
| [13] | EN 1992-1-1:2004 | Table 3.1 and 3.1.3 |
| [14] | fib Bulletin 65, Model Code 2010 | Table 5.1-1 |
| [15] | USDA Wood Handbook, FPL-GTR-282, chapter 5 | Tables 5-2 and 5-3a |
| [16] | the same, chapter 4 | Table 4-6a |
| [17] | Goli et al. 2019, quoting Villari 1868 | Table 1 |
| [18] | Tsai & Hahn, AFML-TR-78-201 | Table 7 |
| [19] | Tsai & Massard, AFWAL-TR-84-4183 | Table 10.1A |
| [20] | Wocke 2013, reprinting Tsai's table | Table 1 |
| [21] | Allegheny Ludlum, Stainless Steels 302, 304, 304L, 305 | |
| [22] | Ledbetter, NBSIR 80-1627 | Table 4 |
| [23] | IS 210:2009 | Annex C |
| [24] | Copper Development Association, C36000 | temper O61 |
| [25] | SIMONA PE 100 black, 2018 | |
| [26] | PPI Handbook of PE Pipe, 2nd edition, chapter 3 | Poisson's ratio |
| [27] | Qenos Alkadyne HDF193B | |

## Laminas and progressive failure

| Constants | Source | Checked against |
|---|---|---|
| T300/BSL914C, all nine values | Soden, Hinton & Kaddour 1998, World-Wide Failure Exercise | [Bhuiyan et al. 2018, Table I](https://www.eecs.uwyo.edu/~larsko/papers/bhuiyan_machine_2018.pdf), which quotes them |
| E-glass/epoxy, 55 % fiber, all nine values | fib Bulletin 40, Gibson, and Daniel & Ishai | [Qureshi 2022, Table 4](https://www.mdpi.com/2079-6439/10/3/27), which has all nine in one table and names the three |
| Degradation factors 0.07 and 0.14 on E1, 0.2 and 0.4 on E2 and G12, for tension and compression | Tan & Perez 1993, pp. 1051-1052, after Tan 1991 | [the paper](https://repositorio.comillas.edu/items/1e02d08d-32a0-43f1-9051-cf010aa0575c). They are fits to AS4/3502 with a hole. 1.2.1 used 0.07 for fibers in both signs and 0.14 for the matrix, which is Tan's factor for *fibers* in compression |

## Fracture

| Constants | Source | Checked against |
|---|---|---|
| Edge crack factor 1.1215222552... | the exact solution for a half-plane (Wigglesworth 1957, Koiter 1965; neither paper was at hand) | computed to 36 digits by `scripts/truth/edge.py`; [arXiv 2502.12367](https://arxiv.org/html/2502.12367v1) prints 1.1215222 |
| Two cracks at a hole: 1.93, 0.539 | Schijve 1983, Eq. 5 | [the report, p. 2](https://resolver.tudelft.nl/uuid:7f2e8654-b9e4-4ec2-8b7c-a8ab12a6fb10); within 0.3 % of Rooke & Tweed's solution as [DST-Group-RR-0437, App. C](https://www.afgrow.net/downloads/documents/Beta-Factors-for-Collinear-Asymmetrical-Cracks-Emanating-from-an-Offset-Circular-Hole-in-a-Rectangular-Plate.pdf) prints it, which `tests/rust_tests_records.tcyr` holds it to. Tada's fit of 1.2.1 is 1 % high for short cracks and 2.1 % low near a = 1.5 r |
| Centre crack in a finite width: 0.025, 0.06 | Tada; his handbook was not at hand | the formula in DST-Group-RR-0437, Eq. 14, and its 0.1 % in [LLNL-JRNL-501931](https://www.osti.gov/servlets/purl/1111131) |

## Fatigue

| Constants | Source | Checked against |
|---|---|---|
| Marin size factor 1.24 d^-0.107, 1.51 d^-0.157 | Shigley: Eq. 6-20 up to the 10th edition, 6-19 in the 11th | [solution manual, ch. 6](https://www.secs.oakland.edu/~latcha/ME4300/SM_PDF/CH6.pdf). The factor 1 below 7.62 mm is the library's; the printed fit starts at 2.79 mm |
| Surface factors | Shigley, 7th to 10th editions | [ch. 6](https://highered.mheducation.com/sites/dl/free/0072520361/82835/samplechapter7.pdf). The 11th edition prints other pairs: ground 1.38 and -0.067, machined 3.04 and -0.217, hot-rolled 38.6 and -0.650 |
| Endurance limit: half the strength, 700 MPa from 1400 MPa on | Shigley, Eq. 6-8 | the same |
| Reliability 1 - 0.08 z | Shigley | z of 90 % is 1.282, of 99.9 % 3.090 ([NIST](https://www.itl.nist.gov/div898/handbook/eda/section3/eda3672.htm)) |

## Plasticity

| Constants | Source | Checked against |
|---|---|---|
| Johnson-Cook, OFHC copper and 4340 steel | Johnson & Cook 1983, Table 1 | [the paper's page image](https://ia800406.us.archive.org/4/items/AConstitutiveModelAndDataForMetals/A%20constitutive%20model%20and%20data%20for%20metals_text.pdf) |
| Johnson-Cook, Ti-6Al-4V: 1098, 1092 MPa, 0.93, 0.014, 1.1; melting at 1605 °C | Lesuer 1999, Tables 7 and 8 | [the report](https://digital.library.unt.edu/ark:/67531/metadc623770/m2/1/high_res_d/11977.pdf) |

## Bone

| Constants | Source | Checked against |
|---|---|---|
| Modulus 3790 ρ³ MPa at 1/s | Carter & Hayes 1977, Eq. 5 | [the paper](https://www.jbjs.org/reader.php?rsuite_id=400151&type=pdf&name=954.pdf) |
| Ultimate compressive strength 68 ρ² ε̇^0.06 MPa, and the same power of the rate on the modulus. Tests at 0.001 to 10 /s | Carter & Hayes 1977, Eqs. 3 and 5 | the same paper |
| Strength 137 a^1.88, 114 a^1.72 MPa, limit 0.317 g/cm³. An ultimate *compressive* strength that finite element models use as yield | Keyak et al. | [Wako et al. 2018, Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6069821/), and [Yosibash, Tal & Trabelsi 2010](https://www.researchgate.net/publication/44570193_Predicting_the_yield_of_the_proximal_femur_using_high-order_finite-element_analysis_with_inhomogeneous_orthotropic_material_properties), which quote them. It is low for dense cortical bone: 130 MPa at 1800 kg/m³ |
| Ash density 0.6 of the apparent density | Schileo et al. 2008: 0.598 | [abstract](https://pubmed.ncbi.nlm.nih.gov/18606417/) |

## Contact

| Formula | Source | Checked against |
|---|---|---|
| Hertz: contact modulus, radius of the circle, peak pressure | Hertz 1882; Johnson 1985 (neither was at hand) | Popov, Heß & Willert 2019, chapter 2 ([open book](https://library.oapen.org/bitstream/20.500.12657/23291/1/1006855.pdf)); two worked examples of [Shigley's solutions, ch. 3](https://www.secs.oakland.edu/~latcha/ME4300/SM_PDF/CH3.pdf), problems 3-149 and 3-151, whose contact radii the proofs reproduce to the digits in print. Their peak pressures, 487.2 and 603.4 MPa, are worked out there from the rounded radii; the exact ones are 487.1 and 603.9 |
| Greatest force of an elastic impact | Popov, Heß & Willert 2019, chapter 2 | the energy of the contact at that force is the kinetic energy: a test |
| Radius of the circle at that force, (15 m v² R² / (16 E*))^(1/5) | the same, Eqs. 2.29 and 2.36 put together | the radius under that force, in the proofs |
| Approach of two spheres, a²/R; duration of an elastic impact, 4/5 B(2/5, 1/2) d/v | Popov, Heß & Willert 2019, Eqs. 2.29 and 2.37 | its 2.94 d/v; the beta function from two series, cut at two places |
| Stresses beneath the circle's middle, and at its edge | Huber 1904 (not at hand) | Popov, Heß & Willert 2019, Eq. 2.32. `scripts/truth/field.py` checks at some points that this field is in equilibrium, compatible and carries Hertz's pressure, and on a grid that its greatest stress is nowhere else |
| Greatest shear stress and its depth; pressure, force and speed at first yield | [Green 2005](https://www.itzhak.green.gatech.edu/rotordynamics/Poisson_ratio_and_critical_values.pdf), Eqs. 4 to 14, for ν from 0 to 1/2 | his fits, Eqs. 10 and 11, for eleven ν: the depth within 0.0006 a, the pressure within 0.0015 Y. For ν below 0 the edge of the circle counts as well, which he leaves out |
| Strip of two cylinders: its half-width and peak pressure | Green 2005, Eqs. 15 and 16 | his Table 1, b = 0.013967 m and 1.556062 GPa; [Shigley 3-19](https://highered.mheducation.com/sites/dl/free/0071311130/365764/Ch03_Section19_Hertz_Contact_Stresses.pdf), a wheel on a rail: b = 0.01214 in. Its 20,980 psi are worked out from that rounded b; the exact one is 20,984 |

## Mixtures

| Formula | Source | Checked against |
|---|---|---|
| Voigt, Reuss, Hill | Voigt 1910, Reuss 1929, Hill 1952 (not at hand) | [Avseth, Mukerji & Mavko, Eqs. 1.1 and 1.2](https://assets.cambridge.org/97805218/16014/excerpt/9780521816014_excerpt.pdf); [Aligholi & Khandelwal 2022, Table 3](https://www.mdpi.com/2076-3263/12/11/413), a rock of four minerals, whose three averages of K and G the proofs reproduce to the digits in print |
| Hashin-Shtrikman bounds, for the least and the greatest modulus each by itself | Hashin & Shtrikman 1963, Walpole 1966 (not at hand) | Avseth, Mukerji & Mavko, Eq. 1.4; [Berryman, SEP-138](https://sepwww.stanford.edu/data/media/public/docs/sep138/jim1/paper_html/node3.html) |
| For which mixtures no narrower bounds exist | Kochmann & Milton 2014, Silvestre 2010 | [arXiv 1401.4142](https://arxiv.org/abs/1401.4142), [arXiv 1010.2278](https://arxiv.org/abs/1010.2278) |

## Heat

| Formula | Source | Checked against |
|---|---|---|
| Strain from a mean coefficient of expansion that counts from a temperature of its own | the definition of the mean coefficient | [Abaqus, Thermal Expansion](https://docs.software.vt.edu/abaqusv2025/English/SIMACAEMATRefMap/simamat-c-thermalexpan.htm) and [code_aster R4.08.01](https://code-aster.org/doc/v16/man_r/r4/r4.08.01.pdf), which have the same correction; EN 1993-1-2, Eq. 3.1a, whose elongation between two temperatures the proofs get back from its mean coefficients |

## Fields

| Statement | Source | Checked against |
|---|---|---|
| λ (B / B_s)² counts from the state in which the domains point every way; from domains across the axis it is 3/2 of that | the definition of λ_s | [Dapino 2002, Eqs. 3, 4, 7 and 8](https://bpb-us-w2.wpmucdn.com/u.osu.edu/dist/6/105859/files/2021/06/14_dapino-korea-2002.pdf) |
