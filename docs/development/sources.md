# Sources of the numbers

Where each constant in the library comes from, and whether it was checked against that source during the port. A value marked
*open* is 1.2.1's, kept because nothing better was at hand; it needs its source looked up.

## Checked

| Constants | Source | Checked against |
|---|---|---|
| Johnson-Cook, OFHC copper and 4340 steel | Johnson & Cook 1983, Table 1 | [the paper's page image](https://ia800406.us.archive.org/4/items/AConstitutiveModelAndDataForMetals/A%20constitutive%20model%20and%20data%20for%20metals_text.pdf) |
| Johnson-Cook, Ti-6Al-4V: 1098, 1092 MPa, 0.93, 0.014, 1.1; melting at 1605 C | Lesuer 1999, Tables 7 and 8 | [the report](https://digital.library.unt.edu/ark:/67531/metadc623770/m2/1/high_res_d/11977.pdf) |
| T300/BSL914C lamina, all nine values | Soden, Hinton & Kaddour 1998, World-Wide Failure Exercise | [Bhuiyan et al. 2018, Table I](https://www.eecs.uwyo.edu/~larsko/papers/bhuiyan_machine_2018.pdf), which quotes them |
| Edge crack factor 1.1215222552... | the exact solution for a half-plane (Wigglesworth 1957, Koiter 1965; neither paper was at hand) | computed to 36 digits by `scripts/truth/edge.py`; [arXiv 2502.12367](https://arxiv.org/html/2502.12367v1) prints 1.1215222 |
| Marin size factor 1.24 d^-0.107, 1.51 d^-0.157 | Shigley, Eq. 6-20 | [solution manual, ch. 6](https://www.secs.oakland.edu/~latcha/ME4300/SM_PDF/CH6.pdf) |
| Bone strength 137 a^1.88, 114 a^1.72 MPa, limit 0.317 g/cm3 | Keyak et al. | [Trabelsi & Yosibash 2010](https://www.researchgate.net/publication/44570193_Predicting_the_yield_of_the_proximal_femur_using_high-order_finite-element_analysis_with_inhomogeneous_orthotropic_material_properties), which quotes them |
| Ash density 0.6 of the apparent density | Schileo et al. 2008: 0.598 for cortical bone, taken for all | [abstract](https://pubmed.ncbi.nlm.nih.gov/18606417/); trabecular bone gave 0.459 +- 0.100, and 0.598 in smaller specimens |
| Bone modulus 3790 rho^3 MPa at 1/s | Carter & Hayes 1977 | [Yosibash et al. 2007, Table 1](https://www.tau.ac.il/~yosibash/papers/JB_07.pdf) gives 2875 rho^3, which is 3790 x 0.01^0.06 |
| Aluminum 6061-T6: yield, tensile strength, density | datasheet; its Poisson's ratio and expansion were not in it | [ASM](https://www.aerospacemetals.com/wp-content/uploads/2023/06/Aluminum-6061-T6-6061-T651.pdf) |
| Stainless steel 304 | datasheet | [ASM](https://www.aerospacemetals.com/wp-content/uploads/2023/07/AISI-Type-304-Stainless-Steel.pdf) |
| Titanium Ti-6Al-4V, annealed, all six values: 113.8 GPa, 0.342, 880 and 950 MPa, 4430 kg/m3, 8.6e-6 /K (20 to 100 C) | datasheet | [ASM](https://www.aerospacemetals.com/wp-content/uploads/2023/07/Titanium-Ti-6Al-4V-Grade-5-Annealed.pdf). 1.2.1 had 114 GPa and 0.33 |
| Copper C11000, annealed (OS050): 120 GPa, 0.34, 69 and 220 MPa, 17e-6 /K | ASM Handbook vol. 2 (1993) | [MakeItFrom](https://www.makeitfrom.com/material-properties/Annealed-OS050-C11000-Copper), which names it, as quoted by a search engine: the page refuses automated readers. 1.2.1 had 117 GPa, 62 and 210 MPa |

## Checked, and a little different

The library keeps 1.2.1's value in each. Published values differ between sources, and these are not proved wrong; whoever
needs a certain alloy and temper should make a material of its own certificate.

| Value | dravya | Source |
|---|---|---|
| Brass C36000, E | 100 GPa | 97 GPa ([E-Z Lok](https://www.ezlok.com/brass-properties)); 117 GPa ([AZoM](https://www.azom.com/article.aspx?ArticleID=6391)) |
| Gray cast iron class 40, Poisson's ratio and tensile strength | 0.26, 293 MPa | 0.24 in tension ([MES](https://www.mesinc.net/wp-content/uploads/2025/03/Gray-Iron-Mechanical-Properties-and-Property-Comparisons.pdf)); 295 MPa ([Nuclear Power](https://nuclear-power.com/nuclear-engineering/metals-what-are-metals/cast-iron/gray-iron-gray-cast-iron/properties-of-gray-cast-iron)) |

## Open

- E-glass/epoxy lamina: 39, 8.6, 3.8 GPa, 0.28; 1080, 620, 39, 128, 89 MPa. Thought to be Daniel & Ishai's table of typical
  unidirectional composites; the book was not at hand.
- Gray cast iron's yield strength, 276 MPa. 1.2.1 calls it the 0.2 % proof stress, but 276 MPa is 40 ksi, the least *tensile*
  strength that gives class 40 its name, so it may be the wrong property. A proof stress from a handbook is needed.
- Degradation factors 0.07 (fiber) and 0.14 (matrix) of the progressive failure model: 1.2.1 gives no source.
- Copper's density, 8960 kg/m3: pure copper's. One supplier gives 8.91 for C11000.
- Structural steel, glass, rubber, concrete, oak, carbon fiber and HDPE: typical values, without a source in 1.2.1.
- Tada's finite-width factor and the crack-at-a-hole fit: from Tada, Paris & Irwin's handbook, which was not at hand.
