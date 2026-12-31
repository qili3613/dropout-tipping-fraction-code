here = DirectoryName[AbsoluteFileName[If[$InputFileName === "", First[$ScriptCommandLine], $InputFileName]]];
read[f_] := Module[{t = Import[FileNameJoin[{ParentDirectory[here], "results", f}], "CSV"]}, AssociationThread[First[t], #] & /@ Rest[t]];
curve = read["curve.csv"];
draws = read["draws.csv"];
keep[d_, lump_] := Select[d, ToUpperCase[ToString[#["lump"]]] === lump &];

ink = RGBColor["#1d1d1b"];
blue = RGBColor["#0072B2"];
orange = RGBColor["#D55E00"];
gray = RGBColor["#9A9A9A"];
W = 504;
H = 276;
k = 1/.72;
txt[s_, p_, a_, d_ : {1, 0}] := Text[Style[s, FontFamily -> "Times New Roman", FontSize -> 10 k, FontColor -> ink, PrivateFontOptions -> {"OperatorSubstitution" -> False}], p, a, d];
solid[col_] := Directive[col, AbsoluteThickness[.75 k], JoinForm["Round"], CapForm["Butt"]];
dashed[col_] := Directive[solid[col], AbsoluteDashing[k {4, 2.5}]];
num[v_] := If[v < 0, "\[Dash]", ""] <> ToString[Abs[v]];

values = Join[Flatten[{#["sharp"], #["sharp_l"], #["even"], #["even_l"]} & /@ curve], #["value"] & /@ draws];
{low, high} = {Min[values], Max[values]} + .05 (Max[values] - Min[values]) {-1, 1};
{y0, y1} = {88, 252};
Y[v_] := N@Rescale[v, {low, high}, {y0, y1}];

panel[lump_, title_, x0_, x1_] := Module[{X, d = keep[curve, lump], p = keep[draws, lump], path},
   X[v_] := N@Rescale[v, {0, 100}, {x0, x1}];
   path[name_] := Line[{X[100 #["rho"]], Y[#[name]]} & /@ d];
   {{RGBColor["#E6E6E6"], AbsoluteThickness[.4 k], Line[{{x0, Y[#]}, {x1, Y[#]}}] & /@ {-50, 50, 100, 150, 200, 250}},
    {gray, Opacity[.5], Disk[{X[100 #["rho"] + RandomReal[{-1.6, 1.6}]], Y[#["value"]]}, 1.1] & /@ p},
    {RGBColor["#555555"], AbsoluteThickness[.4 k], Line[{{x0, Y[0]}, {x1, Y[0]}}]},
    {solid[orange], path["even"]}, {dashed[orange], path["even_l"]},
    {solid[blue], path["sharp"]}, {dashed[blue], path["sharp_l"]},
    {ink, AbsoluteThickness[.5 k], CapForm["Square"], Line[{{x0, y1}, {x0, y0}, {x1, y0}}],
     Line[{{x0 - 3, Y[#]}, {x0, Y[#]}}] & /@ Range[-50, 250, 50], Line[{{X[#], y0}, {X[#], y0 - 3}}] & /@ Range[0, 100, 20]},
    txt[num[#], {x0 - 6, Y[#]}, {1, 0}] & /@ Range[-50, 250, 50],
    txt[num[#], {X[#], y0 - 6}, {0, 1}] & /@ Range[0, 100, 20],
    txt[title, {x0, y1 + 8}, {-1, -1}],
    txt["Fraction of losses allowed to depart (%)", {(x0 + x1)/2, 62}, {0, 0}]}];

key[style_, name_, x_, y_] := {{style, Line[{{x, y}, {x + 24, y}}]}, txt[name, {x + 32, y}, {-1, 0}]};

SeedRandom[1];
figure = Graphics[{
    panel["FALSE", "A. 22 withdrawals only", 44, 244],
    panel["TRUE", "B. All 58 early losses", 294, 494],
    txt["Lower bound on benefit (days)", {9, (y0 + y1)/2}, {0, 0}, {0, 1}],
    {gray, Opacity[.5], Disk[{98, 38}, 1.1]}, txt["Randomly chosen patients (200 draws)", {118, 38}, {-1, 0}],
    key[solid[orange], "Average timing", 86, 23],
    key[dashed[orange], "97.5% lower limit, average timing", 86, 8],
    key[solid[blue], "Worst timing (sharp bound)", 294, 38],
    key[dashed[blue], "97.5% lower limit, worst timing", 294, 23]},
   PlotRange -> {{0, W}, {0, H}}, ImageSize -> k {W, H}, AspectRatio -> H/W, ImagePadding -> 0, PlotRangePadding -> 0, ImageMargins -> 0, Background -> White];
Export[FileNameJoin[{ParentDirectory[here], "figure", "figure1.pdf"}], figure, "PDF"];
