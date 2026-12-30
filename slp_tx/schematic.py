"""Draw the nominal simulated circuit. Primary view deliberately groups parasitics."""
from slp_tx.model import rf_values,carrier,gain
def draw(c):
    wire='#274651'
    green='#007c83'
    orange='#b76021'
    pale='#f4f8f8'
    out=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1240 855" width="1240" height="855" role="img" aria-label="SLP 发射链仿真等效原理图">']
    add=out.append
    add('<rect width="1240" height="855" fill="white"/>')
    def path(d,col=wire,fill='none',w=2):
        add(f'<path d="{d}" stroke="{col}" stroke-linecap="round" stroke-linejoin="round" stroke-width="{w}" fill="{fill}"/>')
    def label(x,y,text,size=16,col=wire,weight=450,anchor='middle'):
        add(f'<text x="{x}" y="{y}" font-family="PingFang SC,Microsoft YaHei,sans-serif" font-weight="{weight}" font-size="{size}" text-anchor="{anchor}" fill="{col}">{text}</text>')
    def node(x,y,col=green):
        add(f'<circle cx="{x}" cy="{y}" r="4" fill="{col}"/>')
    def blk(x,y,w,h,col='#c1d7d9',fill='white'):
        add(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{fill}" stroke="{col}" stroke-width="1.5" rx="7"/>')
    def title(y,name,tag):
        blk(8,y,1224,41,'#e5eeee',pale)
        label(23,y+27,name,19,green,600,'start')
        label(1214,y+26,tag,15,wire,450,'end')
    def ground(x,y):
        path(f'M{x} {y}v7m-12 0h24m-20 5h16m-12 5h8')
    def component(x,y,kind,rot=0):
        add(f'<g transform="translate({x} {y}) rotate({rot})">')
        if kind=='L':
            path('M-30 0h6a6 8 0 0 1 12 0a6 8 0 0 1 12 0a6 8 0 0 1 12 0a6 8 0 0 1 12 0h6')
        if kind=='C':
            path('M-30 0h26m0 -12v24m8 -24v24m0 -12h26')
        if kind=='R':
            path('M-30 0h9l4 -7 7 14 7 -14 7 14 7 -14 7 14 4 -7h8')
        if kind=='D':
            path('M-30 0h60M8 -10v20',orange)
            path('M-8 -10v20L8 0z',orange,orange)
        add('</g>')
    def tap(x,y,text):
        label(x,y-15,text,15,green,620)
        node(x,y)
    def port(x,y,text):
        blk(x-26,y-14,52,28,green,'#e7f6f3')
        label(x,y+6,text,15,green,610)
    def pad(x,y,val):
        blk(x-40,y-26,80,52)
        label(x,y-3,'π 衰减',15)
        label(x,y+17,f'{val:g} dB',14,green)
    title(8,'01　双路串行激励、无源合成与脉冲成形','3.9936 Gbit/s　·　50 Ω 系统　·　脉冲相对空闲态计量')
    for y,txt,name in [(105,'A · P','ap'),(211,'B · N','bn')]:
        blk(25,y-25,92,50)
        label(71,y+6,txt,17,green,600)
        path(f'M117 {y}H138m60 0h20m60 0h70m60 0h29V158')
        for x,k,val in [(168,'R','50 Ω'),(248,'C',f'{c["ac_cap_nf"]} nF'),(378,'R','16.67 Ω')]:
            component(x,y,k)
            label(x,y-18,val,15)
        tap(312,y,name)
    node(437,158)
    path('M437 158h21m60 0h64m60 0h82m60 0h82m60 0h84m80 0h54')
    component(488,158,'R')
    label(488,134,'16.67 Ω',15)
    tap(552,158,'comb')
    vals=c['lpf_nh_pf']
    for i,x in enumerate([612,683,754,825,896]):
        if i%2:
            node(x,158)
            path(f'M{x} 158v8m0 60v3')
            component(x,196,'C',90)
            label(x+20,201,f'{vals[i]} pF',15,wire,450,'start')
            ground(x,229)
        else:
            component(x,158,'L')
            label(x,127,f'{vals[i]} nH',15)
    tap(966,158,'shaped')
    pad(1050,158,c['if_pad_db'])
    port(1170,158,'ifp')
    label(28,267,'A 的 N 端与 B 的 P 端各接 50 Ω。图中合并了电感寄生支路、电容 ESR 和 ESL，独立网表保留这些参数。',15,wire,450,'start')
    title(286,'02　双平衡混频器与本振','四只肖特基二极管　·　每个结串联 0.45 nH　·　同名端口相连')
    # A diamond with clockwise diode conduction, center-tapped secondary ends
    # connect to alternating corners. Use an orthogonal representation.
    add('<circle cx="79" cy="464" r="23" fill="white" stroke="#274651" stroke-width="2"/>')
    path('M63 464q8 -24 16 0t16 0',orange)
    path('M56 464H39v25M102 464h20m60 0h61')
    ground(39,489)
    component(152,464,'R')
    label(152,445,'50 Ω',15)
    label(78,422,'LO',17,orange,600)
    tap(212,464,'lo')
    label(130,555,f'{carrier(c)/1e9:g} GHz　{c["lo_dbm"]:+g} dBm',16)
    def balun(x,n,name):
        blk(x-55,386,110,156)
        label(x,418,name,16,green,600)
        label(x,460,'1 ∶ '+str(n),16)
        label(x,485,'理想变压器',14)
        label(x,512,'中心抽头',14)
    balun(298,c['ring_nlo'],'T1')
    balun(925,c['ring_nrf'],'T2')
    path('M353 402H501M353 464h30v22')
    ground(383,486)
    # lp top left, rp top right, ln bottom right, rn bottom left.
    path('M501 402H585m60 0H729V434m0 60v32H645m-60 0H501V494m0 -60V402')
    for x,y,rot,num,tx,ty in [(615,402,0,1,615,383),(729,464,90,2,758,469),(615,526,180,3,615,555),(501,464,270,4,470,469)]:
        component(x,y,'D',rot)
        label(tx,ty,'D'+str(num),15,orange,600)
    # Connect alternating corners using explicit labels to avoid crossed wires.
    for x,y,txt in [(501,402,'lp'),(729,402,'rp'),(729,526,'ln'),(501,526,'rn')]:
        node(x,y)
        label(x+(-18 if x==501 else 18),y+(-11 if y<450 else 21),txt,15,green,600)
    # Use local net labels on the two lower secondary leads.
    path('M353 526h45M729 402H870M870 526h-50M870 464h-45M980 464h55m80 0h38')
    node(501,526)
    port(424,526,'ln')
    port(794,526,'rn')
    port(799,464,'ifp')
    tap(1008,464,'mix')
    pad(1075,464,c['rf_pad_db'])
    port(1179,464,'feed')
    label(615,469,'SMS7621',16,orange,600)
    label(28,590,'T1 两端为 lp、ln，中心接地。T2 两端为 rp、rn，中心接 IF。二极管沿环依次导通的正方向为 lp → rp → ln → rn → lp。',15,wire,450,'start')
    title(610,'03　射频带通与 50 Ω 负载',f'有限 Q 谐振器等效电路　·　中心 {c["bpf_center_mhz"]/1000:g} GHz　·　Q = {c["bpf_q"]:g}')
    ls,cs,rs,lp,cp,rp=rf_values(c)
    port(58,722,'feed')
    path('M84 722h41m60 0h57m60 0h57m60 0H735m60 0h57m60 0h57m60 0H1150v9')
    for shift in (0,610):
        for x,kind,val in [(155,'R',f'{rs:.2f} Ω'),(272,'L',f'{ls*1e9:.3f} nH'),(389,'C',f'{cs*1e12:.4f} pF')]:
            component(x+shift,722,kind)
            label(x+shift,698,val,15)
    for x,k,v in [(470,'L',f'{lp*1e9:.3f} nH'),(579,'C',f'{cp*1e12:.3f} pF'),(688,'R',f'{rp:.1f} Ω'),(1150,'R','50 Ω')]:
        node(x,722)
        path(f'M{x} 722v9')
        component(x,761,k,90)
        ground(x,791)
        label(x,836,v,15)
    tap(1090,722,'rf')
    label(892,788,'等效值用于频响计算',16,orange)
    label(892,812,'实板需替换为滤波器 S 参数',15)
    add('</svg>')
    return '\n'.join(out)
