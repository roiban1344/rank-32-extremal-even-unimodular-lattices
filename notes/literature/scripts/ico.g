IcoTest := function(file)
  local G, iso, P, S, monos, res, m, H, Hm, ok, h, o, t, mI, n;
  Read(file);
  G := Group(GENS);
  iso := IsomorphismPermGroup(G);
  P := Image(iso);
  mI := -IdentityMat(32);
  S := SL(2,5);
  monos := IsomorphicSubgroups(P, S);
  res := [];
  for m in monos do
    H := Image(m);
    Hm := List(GeneratorsOfGroup(H), x -> PreImagesRepresentative(iso, x));
    Hm := Group(Hm);
    if not mI in Hm then Add(res, "no-1"); continue; fi;
    ok := true;
    for h in List(ConjugacyClasses(Hm), Representative) do
      o := Order(h); t := TraceMat(h);
      if (o=3 and t<>-16) or (o=5 and t<>-8) or (o=6 and t<>16) or (o=10 and t<>8) or (o=4 and t<>0) then ok := false; fi;
    od;
    if ok then Add(res, "ICOSIAN"); else Add(res, "other"); fi;
  od;
  return res;
end;
