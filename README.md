# Two lengths of a vacuum tube

Do the effective lengths inferred from steady molecular transmission and from late exponential escape agree at exactly one physical tube length? The radius and speed are one, both ends absorb and side reflection is diffuse. Page 2 specifies the initial ensembles and both normalizations.

[27-page analysis](proof.pdf) · [text](proof.md) · [sources and checks](log.md)

**For review.** The escape length is smaller near zero and larger for long tubes. The difference has a positive limit about 0.195554 after the same logarithmic term and boundary constant cancel. Only finitely many coincidences are possible and at least one lies strictly between lengths 86 and 87. The proposed question is uniqueness, including possible tangencies.

## Test a strict ordering at fixed length

Tested with Python 3.12.3. For simpler timing use one BLAS thread. The larger certificates may need hundreds of MB of memory.

```sh
python -m pip install python-flint==0.9.0 scipy==1.18.1 numpy==2.5.5
python certify.py 80 below 12000
python certify.py 90 above 18000
python certify.py 86 below 115000
python certify.py 87 above 40000
python certify.py 86 below 130000 --bits 192
python certify.py 87 above 48000 --bits 192
```

[certify.py](certify.py) takes an integer tube length in radii, a proposed direction for the **escape** length relative to the steady length and a mesh size. Page 23 lists further examples. Floating point routines only generate trial vectors. The checker encloses the steady variational bounds and tests the compressed tilted operator with a projection and Taylor error estimate where required. Successful verification prints “certified escape length”. An unsuccessful comparison is inconclusive. These deliberately reversed claims should fail:

```sh
python certify.py 32 above 400
python certify.py 86 above 4000
```

## Validate the ingredients

```sh
python audit.py
python compare.py
```

[audit.py](audit.py) checks 54 cell integrals by direct angular and axial quadrature, four flight moments and the limiting constant. [compare.py](compare.py) uses a separate piecewise linear discretization with the full exponential tilt and checks length derivatives by differences. The numerical scan uses two-grid extrapolation and prints the raw mesh shift. Sign changes in the scan are diagnostic only.

[69 selected development records](development.jsonl) include literature checks, technical drafts, progress updates and test results. These excerpts include superseded calculations; two sections are marked as corrected versions. Use the final files for reproduction. Rebuild the PDF using [layout.tex](layout.tex), Pandoc and TeX Live:

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

## Credit and reuse

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers (50% each), including equal supervision and computing resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with search, derivation, programming, verification and writing.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). The OpenRSI Foundation may archive and redistribute the pinned materials under these terms.
