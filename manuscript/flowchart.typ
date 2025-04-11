#import "@preview/fletcher:0.5.7" as fletcher: diagram, node, edge
#set page(width: auto, height: auto, margin: 5mm, fill: white)
#set text(8pt)

#diagram(
  node-corner-radius: 3pt,
  node-stroke: 1pt,
  node-shape: rect,
  node-inset: 5pt,
  edge-stroke: 1pt,
  mark-scale: 75%,

  node(
    (-165mm, -20mm),
    align(left)[Assigned timing:],
    name: <assigned-timing>,
    width: 19mm,
    fill: gray.lighten(60%),
    stroke: 0pt,
    enclose: ((-165mm, -10mm), (125mm, -31mm)),
    corner-radius: 0pt,
  ),

  node((0mm, 0mm), [Parents\ randomised\ *9,993*], name: <e>),

  node((-80mm, -20mm), [Day -14\ *2,795*], name: <dm14>, width: 19mm),
  node((0mm, -20mm), [Day 0\ *2,850*], name: <d0>, width: 19mm),
  node((80mm, -20mm), [Day 7\ *3,711*], name: <d7>, width: 20mm),

  node((-130mm, -40mm), [No message\ *637*], name: <none>, width: 19mm),

  node((-110mm, -40mm), [Neutral\ *410*], name: <dm14neu>, width: 19mm),
  node((-90mm, -40mm), [Positive\ *899*], name: <dm14pos>, width: 19mm),
  node((-70mm, -40mm), [Risk based\ *989*], name: <dm14ris>, width: 19mm),
  node((-50mm, -40mm), [Social benefit\ *497*], name: <dm14soc>, width: 19mm),

  node((-30mm, -40mm), [Neutral\ *381*], name: <d0neu>, width: 19mm),
  node((-10mm, -40mm), [Positive\ *562*], name: <d0pos>, width: 19mm),
  node((10mm, -40mm), [Risk based\ *912*], name: <d0ris>, width: 19mm),
  node((30mm, -40mm), [Social benefit\ *995*], name: <d0soc>, width: 19mm),

  node((50mm, -40mm), [Neutral\ *899*], name: <d7neu>, width: 19mm),
  node((70mm, -40mm), [Positive\ *885*], name: <d7pos>, width: 19mm),
  node((90mm, -40mm), [Risk based\ *815*], name: <d7ris>, width: 19mm),
  node((110mm, -40mm), [Social benefit\ *1,112*], name: <d7soc>, width: 19mm),

  node(
    (-165mm, -40mm),
    align(left)[Assigned framing:],
    name: <assigned>,
    width: 19mm,
    fill: gray.lighten(80%),
    stroke: 0pt,
    enclose: ((-165mm, -34mm), (125mm, -45mm)),
    corner-radius: 0pt,
  ),

  node((-130mm, -59.3mm), [*637*], name: <none2>, width: 19mm),

  node((-110mm, -59.3mm), [*409*], name: <dm14neu2>, width: 19mm),
  node((-90mm, -59.3mm), [*893*], name: <dm14pos2>, width: 19mm),
  node((-70mm, -59.3mm), [*985*], name: <dm14ris2>, width: 19mm),
  node((-50mm, -59.3mm), [*483*], name: <dm14soc2>, width: 19mm),

  node((-30mm, -59.3mm), [*380*], name: <d0neu2>, width: 19mm),
  node((-10mm, -59.3mm), [*560*], name: <d0pos2>, width: 19mm),
  node((10mm, -59.3mm), [*905*], name: <d0ris2>, width: 19mm),
  node((30mm, -59.3mm), [*984*], name: <d0soc2>, width: 19mm),

  node((50mm, -59.3mm), [*898*], name: <d7neu2>, width: 19mm),
  node((70mm, -59.3mm), [*878*], name: <d7pos2>, width: 19mm),
  node((90mm, -59.3mm), [*811*], name: <d7ris2>, width: 19mm),
  node((110mm, -59.3mm), [*1,110*], name: <d7soc2>, width: 19mm),

  node(
    (-165mm, -60mm),
    align(left)[Index vaccinations:],
    name: <index>,
    width: 19mm,
    fill: gray.lighten(80%),
    stroke: 0pt,
    enclose: ((-165mm, -55mm), (125mm, -63mm)),
    corner-radius: 0pt,
  ),

  node((-120mm, -50mm), [*0*], name: <none3>, width: 10mm, height: 5mm),
  node((-100mm, -50mm), [*1*], name: <dm14neu3>, width: 10mm, height: 5mm),
  node((-80mm, -50mm), [*6*], name: <dm14pos3>, width: 10mm, height: 5mm),
  node((-60mm, -50mm), [*4*], name: <dm14ris3>, width: 10mm, height: 5mm),
  node((-40mm, -50mm), [*14*], name: <dm14soc3>, width: 10mm, height: 5mm),
  node((-20mm, -50mm), [*1*], name: <d0neu3>, width: 10mm, height: 5mm),
  node((0mm, -50mm), [*2*], name: <d0pos3>, width: 10mm, height: 5mm),
  node((20mm, -50mm), [*7*], name: <d0ris3>, width: 10mm, height: 5mm),
  node((40mm, -50mm), [*11*], name: <d0soc3>, width: 10mm, height: 5mm),
  node((60mm, -50mm), [*1*], name: <d7neu3>, width: 10mm, height: 5mm),
  node((80mm, -50mm), [*7*], name: <d7pos3>, width: 10mm, height: 5mm),
  node((100mm, -50mm), [*4*], name: <d7ris3>, width: 10mm, height: 5mm),
  node((120mm, -50mm), [*2*], name: <d7soc3>, width: 10mm, height: 5mm),

  node(
    (-165mm, -50mm),
    align(left)[None eligible:],
    name: <ineligible>,
    width: 19mm,
    fill: gray.lighten(60%),
    stroke: 0pt,
    enclose: ((-165mm, -49mm), (125mm, -51mm)),
    corner-radius: 0pt,
  ),

  edge(<e>, ((), "|-", (0mm, -10mm)), ((), "-|", <none>), <none>, "->"),
  edge(<e>, ((), "|-", (0mm, -10mm)), ((), "-|", <dm14>), <dm14>, "->"),
  edge(<e>, <d0>, "->"),
  edge(<e>, ((), "|-", (0mm, -10mm)), ((), "-|", <d7>), <d7>, "->"),

  edge(<dm14>, ((), "|-", (0mm, -30mm)), ((), "-|", <dm14neu>), <dm14neu>, "->"),
  edge(<dm14>, ((), "|-", (0mm, -30mm)), ((), "-|", <dm14pos>), <dm14pos>, "->"),
  edge(<dm14>, ((), "|-", (0mm, -30mm)), ((), "-|", <dm14ris>), <dm14ris>, "->"),
  edge(<dm14>, ((), "|-", (0mm, -30mm)), ((), "-|", <dm14soc>), <dm14soc>, "->"),

  edge(<d0>, ((), "|-", (0mm, -30mm)), ((), "-|", <d0neu>), <d0neu>, "->"),
  edge(<d0>, ((), "|-", (0mm, -30mm)), ((), "-|", <d0pos>), <d0pos>, "->"),
  edge(<d0>, ((), "|-", (0mm, -30mm)), ((), "-|", <d0ris>), <d0ris>, "->"),
  edge(<d0>, ((), "|-", (0mm, -30mm)), ((), "-|", <d0soc>), <d0soc>, "->"),

  edge(<d7>, ((), "|-", (0mm, -30mm)), ((), "-|", <d7neu>), <d7neu>, "->"),
  edge(<d7>, ((), "|-", (0mm, -30mm)), ((), "-|", <d7pos>), <d7pos>, "->"),
  edge(<d7>, ((), "|-", (0mm, -30mm)), ((), "-|", <d7ris>), <d7ris>, "->"),
  edge(<d7>, ((), "|-", (0mm, -30mm)), ((), "-|", <d7soc>), <d7soc>, "->"),

  edge(<none>, <none2>, "->"),
  edge(<none>, ((), "|-", (0mm, -50mm)), <none3.west>, "->"),
  edge(<dm14neu>, <dm14neu2>, "->"),
  edge(<dm14neu>, ((), "|-", (0mm, -50mm)), <dm14neu3.west>, "->"),
  edge(<dm14pos>, <dm14pos2>, "->"),
  edge(<dm14pos>, ((), "|-", (0mm, -50mm)), <dm14pos3.west>, "->"),
  edge(<dm14ris>, <dm14ris2>, "->"),
  edge(<dm14ris>, ((), "|-", (0mm, -50mm)), <dm14ris3.west>, "->"),
  edge(<dm14soc>, <dm14soc2>, "->"),
  edge(<dm14soc>, ((), "|-", (0mm, -50mm)), <dm14soc3.west>, "->"),

  edge(<d0neu>, <d0neu2>, "->"),
  edge(<d0neu>, ((), "|-", (0mm, -50mm)), <d0neu3.west>, "->"),
  edge(<d0pos>, <d0pos2>, "->"),
  edge(<d0pos>, ((), "|-", (0mm, -50mm)), <d0pos3.west>, "->"),
  edge(<d0ris>, <d0ris2>, "->"),
  edge(<d0ris>, ((), "|-", (0mm, -50mm)), <d0ris3.west>, "->"),
  edge(<d0soc>, <d0soc2>, "->"),
  edge(<d0soc>, ((), "|-", (0mm, -50mm)), <d0soc3.west>, "->"),

  edge(<d7neu>, <d7neu2>, "->"),
  edge(<d7neu>, ((), "|-", (0mm, -50mm)), <d7neu3.west>, "->"),
  edge(<d7pos>, <d7pos2>, "->"),
  edge(<d7pos>, ((), "|-", (0mm, -50mm)), <d7pos3.west>, "->"),
  edge(<d7ris>, <d7ris2>, "->"),
  edge(<d7ris>, ((), "|-", (0mm, -50mm)), <d7ris3.west>, "->"),
  edge(<d7soc>, <d7soc2>, "->"),
  edge(<d7soc>, ((), "|-", (0mm, -50mm)), <d7soc3.west>, "->"),
)
