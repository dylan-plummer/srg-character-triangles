# Burnside count of GL(6,2)-orbits on 15-subsets of the 63 points of PG(5,2) (Theorem 11.5).
G := GL(6, 2);;
pts := Filtered(Elements(GF(2)^6), v -> not IsZero(v));;
act := Action(G, pts, OnRight);;
R := PolynomialRing(Rationals, ["x"]);; x := IndeterminatesOfPolynomialRing(R)[1];;
total := 0;;
for c in ConjugacyClasses(act) do
  g := Representative(c);
  cyc := CycleLengths(g, [1..63]);
  p := Product(cyc, l -> 1 + x^l);
  total := total + Size(c) * CoefficientsOfUnivariatePolynomial(p)[16];
od;
Print("orbits on 15-subsets: ", total / Size(act), "\n");
QUIT;
