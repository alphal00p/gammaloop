#import "../../shared.typ": boundary, callout
#import "/crates/linnest/typst/docs/manual.typ": linnest-guide

#let linnest = [
= Build and draw with Linnest

In this guide we'll build a graph, lay it out, and draw it in Typst. Then we'll
pick out just one end of an edge and see what we can learn about it. You can
look up each function and its options in the #link("reference/typst/")[Typst API reference].

#boundary("Where will you use the graph?", [
  If you're building graphs and running algorithms in an application, use Linnet
  from Rust or Python. If you want to work on the graph, its layout, or the drawing
  in your Typst document, use Linnest. Its WebAssembly plugin gives you access to
  Linnet's graph model, DOT parser, layout algorithms, queries, and drawing styles.
])

#callout("Live examples", [
  Try adding an edge to the first DOT graph. Click the code, edit it, and press
  Play or Ctrl/Cmd+Enter to compile in your browser. Reset restores both the
  original code and the drawing.

  Each example starts with the imports shown under _Choose an import path_.
  You can also watch the layout change as you edit DOT in the
  #link("playground/")[Linnet playground].
])

#linnest-guide

== Continue into the API

To change what connects to what, start with the #link("reference/typst/graph/")[graph module].
It also shows you how to query the result. For positions, see the
#link("reference/typst/layout/")[layout functions]. For the final CeTZ picture, see the
#link("reference/typst/drawing/")[drawing functions]. You'll find separate reference pages
for subgraphs and for composing your own domain templates.
]
