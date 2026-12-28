# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite
module Crest
export total_depth
"""
    total_depth(d, η)

Return total depth.

```jldoctest
total_depth(2, 1)

# output
3
```
"""
total_depth(d, η) = d - η
end
println(check_help(Crest).verdict)
println(check_help(Crest; run=m -> nothing).verdict)
answer(m) = m.total_depth(2, 1) == 3
println(check_help(Crest; run=answer).verdict)
depth(t) = [Crest.total_depth(2,t)]
println(check_solution([0,1], depth, t -> [2+t]; atol=0).verdict)
