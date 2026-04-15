(* ::Package:: *)

(* ::Title:: *)
(* {5,3} Flag Construction \[LongDash] Choose Your Seed *)


(*
  Pick which vertex of the Schwarz triangle to seed from.
  Different seeds \[RightArrow] different polyhedra, all from the same group.
*)


(* ::Section:: *)
(* ===== CHOOSE YOUR POLYHEDRON HERE ===== *)


ClearAll["Global`*"];

(*
  Set $seedChoice to one of these:
  
  VERTEX SEEDS (on two mirrors):
    "V12"  \[RightArrow]  Dodecahedron         (20V, 30E, 12 pentagons)
    "V01"  \[RightArrow]  Icosahedron          (12V, 30E, 20 triangles)
    "V02"  \[RightArrow]  Icosidodecahedron    (30V, 60E, 20\[FilledSmallTriangle] + 12\[Pentagon])
  
  EDGE SEEDS (on one mirror, between two vertices):
    "V12-V01"  \[RightArrow]  Truncated dodecahedron     (60V, 90E, 20\[FilledSmallTriangle] + 12 decagons)
    "V12-V02"  \[RightArrow]  Truncated icosahedron      (60V, 90E, 12\[Pentagon] + 20 hexagons)
    "V01-V02"  \[RightArrow]  Rhombicosidodecahedron     (60V, 120E, 20\[FilledSmallTriangle] + 30\[FilledSmallSquare] + 12\[Pentagon])
  
  INTERIOR SEED (off all mirrors):
    "interior"  \[RightArrow]  Truncated icosidodecahedron (120V, 180E, 30\[FilledSmallSquare] + 20 hexagons + 12 decagons)
*)

$seedChoice = "V12";  (* <--- CHANGE THIS *)


(* ::Section:: *)
(* Generators *)


ptKey[p_] := Round[N[p], 10^-7];

coxeterNormals[p_, q_] := Module[{n0, n1, n2, alpha, beta, x2, y2},
  n0 = {0, 0, 1}; alpha = Pi/p;
  n1 = {Sin[alpha], 0, Cos[alpha]};
  beta = Pi/q;
  x2 = -Cos[beta]/Sin[alpha];
  y2 = Sqrt[Max[0, 1 - x2^2]];
  n2 = {x2, y2, 0}; N /@ {n0, n1, n2}]

reflectionMatrix[normal_] := Module[{n = Normalize[normal]},
  IdentityMatrix[3] - 2 Outer[Times, n, n]]

{n0, n1, n2} = coxeterNormals[5, 3];
r0 = reflectionMatrix[n0];
r1 = reflectionMatrix[n1];
r2 = reflectionMatrix[n2];


(* ::Section:: *)
(* Compute Seed from Choice *)


(* Schwarz triangle vertices *)
V12 = Normalize[N[Cross[n1, n2]]]; If[V12 . n0 < 0, V12 = -V12];
V01 = Normalize[N[Cross[n0, n1]]]; If[V01 . n2 < 0, V01 = -V01];
V02 = Normalize[N[Cross[n0, n2]]]; If[V02 . n1 < 0, V02 = -V02];

seed = Switch[$seedChoice,
  "V12", V12,
  "V01", V01,
  "V02", V02,
  "V12-V01", Normalize[V12 + V01],
  "V12-V02", Normalize[V12 + V02],
  "V01-V02", Normalize[V01 + V02],
  "interior", Normalize[V01 + V12 + V02],
  _, (Print["Unknown seed choice: ", $seedChoice]; V12)
];

$polyName = Switch[$seedChoice,
  "V12", "Dodecahedron",
  "V01", "Icosahedron",
  "V02", "Icosidodecahedron",
  "V12-V01", "Truncated Dodecahedron",
  "V12-V02", "Truncated Icosahedron",
  "V01-V02", "Rhombicosidodecahedron",
  "interior", "Truncated Icosidodecahedron",
  _, "Unknown"
];

Print["=== ", $polyName, " from {5,3} ==="];
Print["Seed choice: ", $seedChoice];
Print["Seed point: ", seed];
Print[""];


(* ::Section:: *)
(* Generate Group *)


generateGroup[generators_] := Module[
  {group, queue, head, current, product, key},
  key[m_] := Round[Flatten[m], 10^-7];
  group = <|key[IdentityMatrix[3]] -> 1|>;
  queue = {IdentityMatrix[3]}; head = 1;
  While[head <= Length[queue],
    current = queue[[head]]; head++;
    Do[product = current . generators[[i]];
      If[!KeyExistsQ[group, key[product]],
        AssociateTo[group, key[product] -> Length[queue] + 1];
        AppendTo[queue, product]],
      {i, Length[generators]}]];
  {queue, group}]

{groupElements, groupLookup} = generateGroup[{r0, r1, r2}];
Print["Group order: ", Length[groupElements]];


(* ::Section:: *)
(* Vertices *)


polyVerts = DeleteDuplicatesBy[
  Table[N[g . seed], {g, groupElements}], ptKey];
Print["Vertices: ", Length[polyVerts]];


(* ::Section:: *)
(* Edges *)


Module[{dists},
  dists = Sort[DeleteDuplicatesBy[
    Flatten[Table[If[i < j, Norm[polyVerts[[i]] - polyVerts[[j]]], Nothing],
      {i, Length[polyVerts]}, {j, Length[polyVerts]}]], Round[#, 0.01] &]];
  $edgeLength = dists[[1]]];

polyEdges = {};
Do[Do[If[Abs[Norm[polyVerts[[i]] - polyVerts[[j]]] - $edgeLength] < 0.05,
    AppendTo[polyEdges, Sort[{i, j}]]],
  {j, i + 1, Length[polyVerts]}], {i, Length[polyVerts]}];
polyEdges = DeleteDuplicates[polyEdges];
Print["Edges: ", Length[polyEdges]];


(* ::Section:: *)
(* Faces via Parabolic Subgroups *)


(*
  Face type A: cosets of \[LeftAngleBracket]r0, r1\[RightAngleBracket] \[RightArrow] orbit of seed gives one face
  Face type B: cosets of \[LeftAngleBracket]r1, r2\[RightAngleBracket] \[RightArrow] orbit of seed gives another face
  Only include if orbit \[GreaterEqual] 3 vertices.
*)

orderPolygon[indices_] := Module[{verts, center, normal, e1, e2, angles},
  verts = polyVerts[[indices]]; center = Mean[verts];
  normal = Normalize[center];
  e1 = Normalize[verts[[1]] - center];
  e2 = Normalize[Cross[normal, e1]];
  angles = Table[ArcTan[(v - center) . e1, (v - center) . e2], {v, verts}];
  indices[[Ordering[angles]]]]

findFacesFromSubgroup[subGenerators_] := Module[
  {subElems, oneFaceVerts, oneFaceIndices, faces = {}, seen = <||>, 
   faceVerts, faceIndices, key},
  {subElems} = {generateGroup[subGenerators][[1]]};
  oneFaceVerts = DeleteDuplicatesBy[Table[N[g . seed], {g, subElems}], ptKey];
  If[Length[oneFaceVerts] < 3, Return[{}]];
  oneFaceIndices = Table[
    First[Select[Range[Length[polyVerts]], ptKey[polyVerts[[#]]] === ptKey[v] &], 0],
    {v, oneFaceVerts}];
  oneFaceIndices = Select[oneFaceIndices, # > 0 &];
  If[Length[oneFaceIndices] < 3, Return[{}]];
  
  Do[
    faceVerts = DeleteDuplicatesBy[Table[N[g . sv], {sv, oneFaceVerts}], ptKey];
    key = Sort[ptKey /@ faceVerts];
    If[!KeyExistsQ[seen, key],
      AssociateTo[seen, key -> True];
      faceIndices = Table[
        First[Select[Range[Length[polyVerts]], ptKey[polyVerts[[#]]] === ptKey[v] &], 0],
        {v, faceVerts}];
      faceIndices = Select[faceIndices, # > 0 &];
      If[Length[faceIndices] >= 3,
        AppendTo[faces, orderPolygon[faceIndices]]]],
    {g, groupElements}];
  faces
]

facesA = findFacesFromSubgroup[{r0, r1}];
facesB = findFacesFromSubgroup[{r1, r2}];

(* For V01-V02 seed, also check \[LeftAngleBracket]r0, r2\[RightAngleBracket] \[LongDash] gives square faces *)
facesC = findFacesFromSubgroup[{r0, r2}];

polyFaces = Join[facesA, facesB, facesC];

Print["Face type A (\[LeftAngleBracket]r0,r1\[RightAngleBracket]): ", Length[facesA], 
  If[Length[facesA] > 0, " \[Times] " <> ToString[Length[facesA[[1]]]] <> "-gons", ""]];
Print["Face type B (\[LeftAngleBracket]r1,r2\[RightAngleBracket]): ", Length[facesB],
  If[Length[facesB] > 0, " \[Times] " <> ToString[Length[facesB[[1]]]] <> "-gons", ""]];
If[Length[facesC] > 0,
  Print["Face type C (\[LeftAngleBracket]r0,r2\[RightAngleBracket]): ", Length[facesC],
    " \[Times] " <> ToString[Length[facesC[[1]]]] <> "-gons"]];
Print["Total faces: ", Length[polyFaces]];
Print["Euler: V-E+F = ", Length[polyVerts] - Length[polyEdges] + Length[polyFaces]];
Print[""];


(* ::Section:: *)
(* Enumerate Flags *)


flagList = {};
Do[
  Module[{faceEdges},
    faceEdges = Select[Range[Length[polyEdges]], 
      SubsetQ[polyFaces[[fi]], polyEdges[[#]]] &];
    Do[Do[AppendTo[flagList, {vi, ei, fi}],
      {vi, polyEdges[[ei]]}], {ei, faceEdges}]],
  {fi, Length[polyFaces]}];
flagList = DeleteDuplicates[flagList];
flagIndex = Association[Table[flagList[[i]] -> i, {i, Length[flagList]}]];

nFlags = Length[flagList];
Print["Flags: ", nFlags];


(* ::Section:: *)
(* Flag Adjacency *)


r0neighbor[{v_, e_, f_}] := 
  {First[Select[polyEdges[[e]], # != v &]], e, f}

r1neighbor[{v_, e_, f_}] := Module[{faceEdges, otherEdge},
  faceEdges = Select[Range[Length[polyEdges]], 
    SubsetQ[polyFaces[[f]], polyEdges[[#]]] &];
  otherEdge = First[Select[faceEdges, # != e && MemberQ[polyEdges[[#]], v] &]];
  {v, otherEdge, f}]

r2neighbor[{v_, e_, f_}] := 
  {v, e, First[Select[Range[Length[polyFaces]], 
    # != f && SubsetQ[polyFaces[[#]], polyEdges[[e]]] &]]}

Module[{errors = 0},
  Do[If[!KeyExistsQ[flagIndex, r0neighbor[fl]], errors++];
    If[!KeyExistsQ[flagIndex, r1neighbor[fl]], errors++];
    If[!KeyExistsQ[flagIndex, r2neighbor[fl]], errors++],
    {fl, flagList}];
  Print["Adjacency errors: ", errors]];
Print[""];


(* ::Section:: *)
(* BFS *)


Module[{visited, queue, parents, reflections, head, current, nb, nbIdx},
  visited = ConstantArray[False, nFlags];
  queue = {1}; parents = {0}; reflections = {"start"};
  visited[[1]] = True; head = 1;
  While[head <= Length[queue],
    current = queue[[head]]; head++;
    Do[nb = Switch[rName, "r0", r0neighbor, "r1", r1neighbor, "r2", r2neighbor][
        flagList[[current]]];
      nbIdx = flagIndex[nb];
      If[!visited[[nbIdx]], visited[[nbIdx]] = True;
        AppendTo[queue, nbIdx];
        AppendTo[parents, First[Position[queue, current]][[1]]];
        AppendTo[reflections, rName]],
      {rName, {"r0", "r1", "r2"}}]];
  bfsOrder = queue; bfsParents = parents; bfsReflections = reflections];
Print["BFS visited: ", Length[bfsOrder], " / ", nFlags, " flags"];
Print[""];


(* ::Section:: *)
(* Colors *)


flagTriangle[{v_, e_, f_}] := {
  polyVerts[[v]], Mean[polyVerts[[polyEdges[[e]]]]], Mean[polyVerts[[polyFaces[[f]]]]]}

(* Auto-generate face colors: one per face, grouped by type *)
$faceColors = Module[{cols = {}, hue},
  (* Type A faces *)
  Do[hue = 0.55 + 0.4 i/Max[1, Length[facesA]];
    AppendTo[cols, Hue[Mod[hue, 1], 0.5, 0.85]], {i, Length[facesA]}];
  (* Type B faces *)
  Do[hue = 0.0 + 0.4 i/Max[1, Length[facesB]];
    AppendTo[cols, Hue[Mod[hue, 1], 0.45, 0.9]], {i, Length[facesB]}];
  (* Type C faces *)
  Do[hue = 0.15 + 0.3 i/Max[1, Length[facesC]];
    AppendTo[cols, Hue[Mod[hue, 1], 0.4, 0.95]], {i, Length[facesC]}];
  cols];

$r0Color = RGBColor[0.9, 0.25, 0.2];
$r1Color = RGBColor[0.2, 0.85, 0.3];
$r2Color = RGBColor[0.25, 0.5, 1.0];
$flagOpacity = 0.15;


(* ::Section:: *)
(* Rendering *)


renderStep[stepIndex_] := Module[
  {graphics = {}, activeFlags, currentFI, parentPos, parentFI, reflName,
   activeVertKeys, visibleVerts, visibleEdges, title, subtitle},
  
  activeFlags = bfsOrder[[1 ;; stepIndex]];
  currentFI = bfsOrder[[stepIndex]];
  parentPos = bfsParents[[stepIndex]];
  parentFI = If[parentPos > 0, bfsOrder[[parentPos]], 0];
  reflName = bfsReflections[[stepIndex]];
  
  activeVertKeys = DeleteDuplicates[
    ptKey /@ Table[polyVerts[[flagList[[fi]][[1]]]], {fi, activeFlags}]];
  visibleVerts = Select[polyVerts, MemberQ[activeVertKeys, ptKey[#]] &];
  visibleEdges = Select[polyEdges,
    MemberQ[activeVertKeys, ptKey[polyVerts[[#[[1]]]]]] && 
    MemberQ[activeVertKeys, ptKey[polyVerts[[#[[2]]]]]] &];
  
  (* Faint face outlines *)
  Do[AppendTo[graphics, {EdgeForm[{GrayLevel[0.25], Thickness[0.001]}], 
    FaceForm[Opacity[0.02, GrayLevel[0.3]]], 
    Polygon[polyVerts[[polyFaces[[i]]]]]}], {i, Length[polyFaces]}];
  
  (* Active flag triangles *)
  Do[Module[{fi = activeFlags[[ai]], fl, tri, fIdx, col, V, M, C,
    isCurrent, isParent, sideOp, th},
    fl = flagList[[fi]]; tri = flagTriangle[fl];
    fIdx = fl[[3]]; col = $faceColors[[Min[fIdx, Length[$faceColors]]]];
    isCurrent = (fi == currentFI); isParent = (fi == parentFI);
    
    AppendTo[graphics, {EdgeForm[], FaceForm[Opacity[$flagOpacity, col]], Polygon[tri]}];
    If[isCurrent, AppendTo[graphics, {EdgeForm[], 
      FaceForm[Opacity[0.35, Lighter[col, 0.3]]], Polygon[tri]}]];
    
    {V, M, C} = tri;
    sideOp = Which[isCurrent, 0.95, isParent, 0.6, True, 0.08];
    th = Which[isCurrent, 0.005, isParent, 0.004, True, 0.001];
    AppendTo[graphics, {$r0Color, Opacity[sideOp], Thickness[th], Line[{M, C}]}];
    AppendTo[graphics, {$r1Color, Opacity[sideOp], Thickness[th], Line[{V, C}]}];
    AppendTo[graphics, {$r2Color, Opacity[sideOp], Thickness[th], Line[{V, M}]}]],
    {ai, Length[activeFlags]}];
  
  If[parentFI > 0,
    Module[{pC = Mean[flagTriangle[flagList[[parentFI]]]], 
      cC = Mean[flagTriangle[flagList[[currentFI]]]]},
      AppendTo[graphics, {Yellow, Opacity[0.85], Thickness[0.004],
        Arrowheads[0.018], Arrow[{pC, cC}]}]]];
  
  AppendTo[graphics, {White, Opacity[0.4], Thickness[0.002],
    Line[polyVerts[[#]]] & /@ visibleEdges}];
  If[Length[visibleVerts] > 0,
    AppendTo[graphics, {GrayLevel[0.8], Sphere[#, 0.015] & /@ visibleVerts}]];
  AppendTo[graphics, {RGBColor[0.1, 0.95, 0.3], 
    Sphere[polyVerts[[flagList[[currentFI]][[1]]]], 0.03]}];
  If[parentFI > 0, AppendTo[graphics, {RGBColor[1, 0.85, 0], 
    Sphere[polyVerts[[flagList[[parentFI]][[1]]]], 0.025]}]];
  
  If[stepIndex == 1,
    title = "Flag 1/" <> ToString[nFlags] <> ": Fundamental region",
    title = StringJoin["Flag ", ToString[stepIndex], "/", ToString[nFlags],
      ": Reflect flag ", ToString[parentPos], " across ", reflName]];
  subtitle = StringJoin["Flags: ", ToString[stepIndex], "/", ToString[nFlags],
    "   V: ", ToString[Length[visibleVerts]], "/", ToString[Length[polyVerts]],
    "   E: ", ToString[Length[visibleEdges]], "/", ToString[Length[polyEdges]]];
  
  Graphics3D[graphics, Boxed -> False,
    PlotLabel -> Column[{
      Style[$polyName <> " {5,3}", 12, Bold, White],
      Style[title, 11, Bold, RGBColor[0.3, 0.75, 1]],
      Style[subtitle, 9, Italic, GrayLevel[0.55]]
    }, Alignment -> Center],
    Lighting -> {{"Directional", White, {2, 2, 3}},
      {"Directional", GrayLevel[0.4], {-2, -1, -1}},
      {"Ambient", GrayLevel[0.35]}},
    ViewPoint -> {2.5, 1.8, 1.5}, ImageSize -> 600, Background -> White]
]


(* ::Section:: *)
(* Legend *)


flagLegend[] := Column[{
  Style[$polyName <> " from {5,3}", 14, Bold, White],
  Style[StringJoin[ToString[Length[polyVerts]], " vertices, ", 
    ToString[Length[polyEdges]], " edges, ", ToString[Length[polyFaces]], " faces"], 
    10, GrayLevel[0.7]],
  Style[ToString[nFlags] <> " flags, one per step.", 10, GrayLevel[0.7]],
  "",
  Style["FLAG SIDES:", 11, Bold, White],
  Row[{Graphics[{$r0Color, Thickness[0.08], Line[{{0, 0}, {1, 0}}]}, ImageSize -> {25, 8}],
    Style["  r0 (M\[LongDash]C): changes vertex", 10, White]}],
  Row[{Graphics[{$r1Color, Thickness[0.08], Line[{{0, 0}, {1, 0}}]}, ImageSize -> {25, 8}],
    Style["  r1 (V\[LongDash]C): changes edge", 10, White]}],
  Row[{Graphics[{$r2Color, Thickness[0.08], Line[{{0, 0}, {1, 0}}]}, ImageSize -> {25, 8}],
    Style["  r2 (V\[LongDash]M): changes face", 10, White]}],
  "",
  Style["SEED CHOICES:", 11, Bold, White],
  Style["  \"V12\"  \[RightArrow] Dodecahedron (20V)", 10, 
    If[$seedChoice == "V12", RGBColor[0.3, 0.95, 0.3], GrayLevel[0.6]]],
  Style["  \"V01\"  \[RightArrow] Icosahedron (12V)", 10, 
    If[$seedChoice == "V01", RGBColor[0.3, 0.95, 0.3], GrayLevel[0.6]]],
  Style["  \"V02\"  \[RightArrow] Icosidodecahedron (30V)", 10, 
    If[$seedChoice == "V02", RGBColor[0.3, 0.95, 0.3], GrayLevel[0.6]]],
  Style["  \"V12-V01\"  \[RightArrow] Truncated Dodecahedron (60V)", 10, 
    If[$seedChoice == "V12-V01", RGBColor[0.3, 0.95, 0.3], GrayLevel[0.6]]],
  Style["  \"V12-V02\"  \[RightArrow] Truncated Icosahedron (60V)", 10, 
    If[$seedChoice == "V12-V02", RGBColor[0.3, 0.95, 0.3], GrayLevel[0.6]]],
  Style["  \"V01-V02\"  \[RightArrow] Rhombicosidodecahedron (60V)", 10, 
    If[$seedChoice == "V01-V02", RGBColor[0.3, 0.95, 0.3], GrayLevel[0.6]]],
  Style["  \"interior\"  \[RightArrow] Truncated Icosidodecahedron (120V)", 10, 
    If[$seedChoice == "interior", RGBColor[0.3, 0.95, 0.3], GrayLevel[0.6]]]
}, Spacings -> 0.2, Background -> GrayLevel[0.08],
  FrameMargins -> 12, Frame -> True, FrameStyle -> GrayLevel[0.3]]


(* ::Section:: *)
(* Run *)


flagLegend[]

Do[
  Module[{frame, stepLabel},
    If[k == 1,
      stepLabel = "Flag 1/" <> ToString[nFlags] <> ": Fundamental region",
      stepLabel = StringJoin["Flag ", ToString[k], "/", ToString[nFlags],
        ": Reflect flag ", ToString[bfsParents[[k]]], " across ", bfsReflections[[k]]]];
    frame = renderStep[k];
    CellPrint[Cell[stepLabel, "Subsubsection",
      FontColor -> RGBColor[0.3, 0.75, 1]]];
    CellPrint[ExpressionCell[frame, "Output"]]],
  {k, 1, nFlags}];

CellPrint[Cell[StringJoin["Complete: ", $polyName, "\n",
  ToString[nFlags], " flags, ", ToString[Length[polyVerts]], " vertices, ",
  ToString[Length[polyEdges]], " edges, ", ToString[Length[polyFaces]], " faces"],
  "Subsection", FontColor -> RGBColor[0.3, 0.75, 1]]];




