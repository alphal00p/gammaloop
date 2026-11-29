# FeynKit counterterm extraction

`feynkit-counterterm` extracts the local ultraviolet data of a Feynman diagram
symbolically: the Taylor operator with an auxiliary mass to the superficial
degree of divergence, the Dirac algebra in the BMHV scheme of Idenso, the
`d`-dimensional tensor reduction of FeynKit with the barred and hatted loop
momenta written through embedding tensors, the one-loop vacuum integrals in
closed form exact in `eps` (MS-bar measure), and the Laurent series in `eps`
with the evanescent tag `eta` kept. The result, `CountertermLaurent`, has open
ports (the external indices and spinor ends of the graph) and the pole
operators `K`, `K_f`, `K_eta` of the BMHV renormalisation recipe.

The crate depends only on FeynKit, Idenso and Spenso; it is independent of
GammaLoop. The interfaces are those of an order-`l` calculation; loop order one
is implemented. See the crate documentation for the conventions.
