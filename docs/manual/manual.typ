// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#set cite(form:"prose")
#show: manual.with(subtitle:"Can I trust this wave?",opening:[
  A solver returns the right elevation and velocity at every time requested. It conserves energy and comes back to the start when the velocity is reversed. In the first interval alone it has made one complete oscillation too many.

  #v(4mm)
  #drawing("sample",placement:none,width:100%,caption:[Elevation at an antinode of a standing mode. The circles are the observations at times zero, one and two. Both waves pass through all three. A measurement at half a time unit separates them. All variables are dimensionless.]) <fig-sample>
  #v(4mm)
  WaterWaveTestSuite compares waves. Each comparison answers one question. This book shows which question to ask, how much error to allow and which second observation can expose a convincing but wrong answer.
])
#include "sample.typ"
#include "refine.typ"
#include "motion.typ"
#include "practice.typ"
#include "operators.typ"
#include "tutorials.typ"
#include "report.typ"
#include "models.typ"
#pagebreak()
= Public names and sources <names>
#reference()
#heading(level:2,numbering:none,outlined:false)[Sources]
#bibliography("/refs.bib",style:"/WaterWaveDocs/references.csl",title:none)
