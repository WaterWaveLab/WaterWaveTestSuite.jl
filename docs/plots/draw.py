# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import hs, plt, np, values, curve, legend, save

t, exact, wrong = values('sample')
fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.45))
for i, (series, title) in enumerate(((exact, 'Unit frequency'), (wrong, 'One extra cycle per unit time'))):
    ax.plot(t, series, **dict(hs.series(i), marker='none'), label=title, lw=1.4)
ax.scatter(t[::256], exact[::256], s=52, marker='o', facecolor='white',
           edgecolor=hs.INK, zorder=3, label='Samples')
ax.set(xlabel='Time  $t$', ylabel='Elevation at the antinode', xticks=[0,.5,1,1.5,2],
       ylim=(-1.15,1.15))
legend(ax, 3)
save(fig,'sample','Two computed cosine traces agree at all three integer times and disagree between them.')

n, single, double, lead = values('refine')
fig, ax = plt.subplots(figsize=(hs.WIDTH, 3.05))
ax.set(xscale='log',yscale='log',xlabel='Number of steps to time 6',ylabel='Absolute error of the mode')
curve(ax,0,n,double,'Double precision')
curve(ax,1,n,single,'Single precision')
ax.plot(n[3:],lead[3:],ls=':',color=hs.SLATE,lw=1.5,label='Leading term  $54/n^3$')
ax.minorticks_off()
legend(ax,3)
save(fig,'refine','A cubic approximation to a rotation converges with order three until arithmetic dominates. Single precision departs first.')

fig, (a,b) = plt.subplots(1,2,figsize=(hs.WIDTH,2.7),layout='constrained')
t,h,d = values('drift')
for i, m in enumerate((8,16,32)):
    mask = h == 1/m
    curve(a,i,t[mask],d[mask],f'1/{m}',10)
a.set(xlabel='Time  $t$', ylabel='Relative energy change',yscale='log',xscale='log')
legend(a,3)
h,x,y,lead = values('steps')
curve(b,0,h,y,'Double')
curve(b,1,h,x,'Single')
b.plot(h,lead,ls=':',lw=1.4,color=hs.SLATE,label='Cubic')
b.set(xlabel='Step  $h$',yscale='log',xscale='log')
legend(b,3)
for ax in (a,b):
    ax.minorticks_off()
save(fig,'drift','Left, absolute relative energy drift grows nearly linearly at three fixed steps. Right, the drift at time 64 falls roughly as the cube of the step in double precision, then departs.')

fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.95), layout='constrained')
hd, fwd, cen, cs = values('derivative')
a.plot(hd, fwd, label='Forward', **hs.series(1), markersize=4, markevery=(0, 2),
       linewidth=1.35, markeredgewidth=1)
a.plot(hd, cen, label='Centred', **hs.series(2), markersize=4, markevery=(1, 2),
       linewidth=1.35, markeredgewidth=1)
a.plot(hd, cs, label='Complex step', **hs.series(0), markersize=4, markevery=(0, 2),
       linewidth=1.35, markeredgewidth=1)
a.set(xlabel='Step  $h$', ylabel='Error in group speed', xscale='log', yscale='log',
      ylim=(1e-17, 5e-1))
legend(a, 2)

ht, r1, r2, r3, rw = values('taylor')
curve(b, 3, ht, rw, 'Faulty $p = 1$', 2)
curve(b, 0, ht, r1, 'Order $p = 1$', 2)
curve(b, 2, ht, r2, 'Order $p = 2$', 2)
mask3 = r3 > 0
curve(b, 1, ht[mask3], r3[mask3], 'Order $p = 3$', 2)
b.set(xlabel='Step  $h$', ylabel='Taylor remainder', xscale='log', yscale='log',
      ylim=(1e-17, 5e-1))
legend(b, 2)
for ax in (a, b):
    ax.minorticks_off()
save(fig, 'derivative', 'Left, forward and centred differences of the group speed lose digits to cancellation for small steps, whereas the complex step reaches double-precision rounding without cancellation. Right, Taylor remainders decay as h^(p+1) for exact jets of orders one to three, while a one-per-cent error in the first derivative drops the slope to one.')

t, one, two = values('tut_phase')
fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.5))
curve(ax, 0, t, one, 'One extra cycle', 32)
curve(ax, 1, t, two, 'Two extra cycles', 32)
ax.set(xlabel='Time in units of inverse frequency', ylabel='Mode error',
       xticks=t[::32], yticks=[0, .5, 1, 1.5, 2], ylim=(-.12, 2.12))
legend(ax)
save(fig, 'tut_phase', 'At half time the error is two for one extra cycle and zero for two extra cycles. A quarter sample exposes both.')

n, single, double, floor = values('tut_floor')
fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.7))
ax.set(xscale='log', yscale='log', xlabel='Steps to unit time',
       ylabel='Mode error', xticks=n, xticklabels=[str(int(x)) for x in n])
ax.minorticks_off()
ax.plot(n, double, label='Float64', **hs.series(0), markersize=8,
        linewidth=1.35, markeredgewidth=1)
curve(ax, 1, n, single, 'Float32')
ax.plot(n, floor, color=hs.SLATE, ls=':', lw=1.6, label='Float32 floor')
legend(ax, 3)
save(fig, 'tut_floor', 'Errors decrease by about four per doubling in both precisions. Only the first three single precision samples exceed the dotted floor.')

case, pairing, tangent = values('tut_operators')
fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.35))
for i, (series, title) in enumerate(((pairing, 'Pairing gap'), (tangent, 'Tangent error'))):
    x = case + (2*i - 1) * .085
    style = hs.series(i)
    ax.vlines(x, 0, series, color=style['color'], lw=1.5)
    ax.plot(x, series, label=title, **dict(style, linestyle='none'), markersize=6)
ax.set(xticks=case, xticklabels=['Forward twice', 'Diagonal pair', 'Full pair'],
       xlim=(.55, 3.45), ylim=(-.35, 5.35), yticks=range(6), ylabel='Absolute discrepancy')
legend(ax)
save(fig, 'tut_operators', 'Reusing the forward action gives a pairing gap of five. A diagonal pair agrees internally but misses the tangent by four. The full pair satisfies both tests.')
