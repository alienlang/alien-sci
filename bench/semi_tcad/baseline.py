# Benchmark-only scalar kernels. The fixture constants specialize the general library paths.
from math import exp, log, log1p, sqrt, expm1, isfinite
from time import perf_counter_ns
from typing import TypeAlias
import numpy as np

Vec: TypeAlias = memoryview
Mut: TypeAlias = memoryview
U: TypeAlias = int

def zeroes(n: int) -> Mut:
    return memoryview(np.zeros(n, dtype=np.float64))

def mix_hash(h: U, v: float) -> U:
    return ((h ^ int(v + (0.5 if v >= 0.0 else -0.5))) * 16777619) & 4294967295

VT = 0.025851999786435535
NI = 1e-06
LIFE = 1e-05
K0 = 0.23929942207797505
RATE = 1.1461252465728474e-25
AMP = 27958.142250000004
CONTACT = 13.815510557965274
COEFF = (
    0.2180670574389059, 0.278516128238579, 0.09410600002076248, 0.01582511372066704, -0.0005024422023000812,
    -0.0009439159098159648, -0.00019350643061171472, 8.555576597813427e-06, 1.3376275528654283e-05, 2.6783428066982147e-06,
    -1.6608075701188068e-07, -2.0345763467480925e-07, -3.894941611967927e-08, 3.1724261887973743e-09, 3.2020982180058825e-09,
    5.816808160943968e-10, -5.969045134436476e-11, -5.1423402888371493e-11, -8.819257749124975e-12, 1.1104032429023251e-12,
    8.365954679611238e-13, 1.3486278976558415e-13, -2.0473564180458447e-14, -1.3729965429634133e-14, -2.0711516168464018e-15,
    3.7478491887677143e-16, 2.267065299476559e-16, 3.184407192044057e-17, -6.819753830038609e-18, -3.758353730019864e-18,
    -4.866703945565153e-19, 1.159942543718156e-19, 0.25629258881119144, 0.3420281148570493, 0.131345507258956,
    0.03153614740768752, 0.004192257407620752, -6.17871543376733e-05, -0.00015874524773562968, -2.9554672305767002e-05,
    7.346542238894016e-07, 1.5047062539629072e-06, 2.881800441373024e-07, -1.1557394626563764e-08, -1.7219171738633884e-08,
    -3.242424179821935e-09, 1.8505324090735554e-10, 2.1745257795668317e-10, 3.9569013686423014e-11, -2.9924231526611637e-12,
    -2.9185447850707674e-12, -5.082028008992687e-13, 4.877702265683615e-14, 4.081281105436321e-14, 6.754216145258199e-15,
    -8.001048940232834e-16, -5.876979313213739e-16, -9.191432706039599e-17, 1.3190030097413412e-17, 8.649130014856963e-18,
    1.2715839079684913e-18, -2.1824901832185635e-19, -1.2967946658532776e-19, -1.9750130351840254e-20, 1.4254574889681975,
    0.8028118507213973, -0.034307398856893316, -0.01197855176101542, 0.0043869908868587534, -0.00040363162007613475,
    -0.0001486590414545627, 5.817090237663701e-05, -5.065782948829955e-06, -2.260818833840968e-06, 8.477487731631281e-07,
    -6.610135393077527e-08, -3.6217273986906956e-08, 1.288234564415457e-08, -8.729936572081586e-10, -5.953420166083917e-10,
    2.0048864292046446e-10, -1.1406087041412914e-11, -9.936110364619397e-12, 3.166981896158238e-12, -1.439758288893025e-13,
    -1.6742779028530527e-13, 5.0516684347071175e-14, -1.6919022021271878e-15, -2.8390148857840014e-15, 8.110719759600251e-16,
    -1.6991090209521294e-17, -4.8343017066625795e-17, 1.3079173027053471e-17, -1.0167064283702388e-19, -8.289359062095727e-19,
    2.2561290284232117e-19, 3.23392547573423, 2.885222376793288, 0.4073952012412064, -0.012898129914584023,
    -0.0028937300352348213, 0.0009071299856626633, -7.696708707546196e-05, -2.0513322643676104e-05, 7.553965151309748e-06,
    -6.570590802214537e-07, -2.1947174799101923e-07, 8.036054974091228e-08, -6.581974964577487e-09, -2.718790794592215e-09,
    9.62691975768783e-10, -7.156548667524154e-11, -3.649599559793617e-11, 1.2377926663828463e-11, -8.096149409761751e-13,
    -5.153755018805313e-13, 1.6672048432217603e-13, -9.261548249346016e-15, -7.533449458328599e-15, 2.3198130100582763e-15,
    -1.0429059047404559e-16, -1.1288095189732742e-16, 3.305441894448295e-17, -1.1136978265531798e-18, -1.7229062470150768e-18,
    4.793587347516351e-19, -1.0018832315432455e-20, -2.660680626400854e-20, 2.9141416367152977, 0.6775211182932647,
    -0.04394624873648156, 0.005825595781828244, -0.0008648589073806679, 0.00011001789007653857, -6.973305225404043e-06,
    -1.7162674146724859e-06, 8.598115820406298e-07, -2.330667869764057e-07, 4.850319115908249e-08, -8.130620247083109e-09,
    1.0210682496100143e-09, -5.31884234118402e-11, -1.9430558639433458e-11, 8.750505734367626e-12, -2.3248971670941315e-12,
    4.83102176973118e-13, -8.120709945388363e-14, 1.0131959673292447e-14, -4.635652943022566e-16, -2.2437853982483677e-16,
    9.682521229593729e-17, -2.5528526158076546e-17, 5.285000007342017e-18, -8.829330804695763e-19, 1.0808994800285751e-19,
    -4.097628273855239e-21, -2.7354803804255413e-21, 1.1281016265786487e-21, -2.936552521279012e-22, 5.912763826762427e-23,
    14.792169674419908, 8.808344283250616, 0.5037716418835773, -0.02154069491455044, 0.0021433417094068896,
    -0.00025736568064657915, 2.7933539372802764e-05, -1.6785250301667154e-06, -2.78100117693015e-07, 1.3521806514692457e-07,
    -3.374042500939839e-08, 6.474834942200792e-09, -1.0096789779589084e-09, 1.2005755479801318e-10, -6.636313837093695e-12,
    -1.7105661472339327e-12, 7.750690835057351e-13, -1.979726530270807e-13, 3.941418477498546e-14, -6.374489538914319e-15,
    7.767253659837963e-16, -4.002789332844238e-17, -1.3557955477279061e-17, 5.9700138449069754e-18, -1.540349567338922e-18,
    3.1061460349216944e-19, -5.0702044993027123e-20, 6.15696701258505e-21, -2.799468899084868e-22, -1.2629673058270395e-22,
    5.333318356898871e-23, -1.3276019791702423e-23, 4.329808237208011, 0.7411417017578222, -0.032563473800727445,
    0.002931605145098533, -0.00033906747315329283, 4.526046542989007e-05, -6.651314384195532e-06, 1.0394225600516913e-06,
    -1.6693456181221145e-07, 2.6623601219340342e-08, -4.0771483583404026e-09, 5.781061938322636e-10, -7.19112405355635e-11,
    6.872674603274277e-12, -1.9872374315136905e-13, -1.2409129185710624e-13, 4.423414563185602e-14, -1.0548707014567737e-14,
    2.137333606472092e-15, -3.9408079403815343e-16, 6.814552717346397e-17, -1.1220722235640072e-17, 1.771009326985354e-18,
    -2.6790830250586247e-19, 3.8560211384455446e-20, -5.187294667280867e-21, 6.26800400394696e-22, -6.098502351765964e-23,
    2.578398531114009e-24, 7.558611296523112e-25, 0.0, 0.0, 44.863499258391776,
    21.730449870541875, 0.9227626207659045, -0.026853671939645125, 0.0018039654247929016, -0.00016620807938454865,
    1.8425434529099325e-05, -2.315849936565472e-06, 3.164996746351097e-07, -4.5238170403853066e-08, 6.51137375637702e-09,
    -9.102811631374635e-10, 1.1900698317270612e-10, -1.3790868613925408e-11, 1.2494224812734613e-12, -4.049298146387084e-14,
    -1.7741028881646643e-14, 6.190707650791754e-15, -1.4103647528513313e-15, 2.7226158938139837e-16, -4.7857508975314176e-17,
    7.901728315057059e-18, -1.2446379469475979e-18, 1.8830968648165807e-19, -2.73667716695229e-20, 3.793341210353946e-21,
    -4.9291499335203435e-22, 5.780138823124261e-23, -5.526591625565004e-24, 2.762581585255277e-25, 0.0,
    0.0, 5.9363359800843565, 0.8612017963264441, -0.031548874161586624, 0.0023258857725682505,
    -0.00021554516837092268, 2.249780992939096e-05, -2.5307096183495965e-06, 3.0009988699644925e-07, -3.7053759679520073e-08,
    4.728730362730051e-09, -6.209791090282693e-10, 8.369058123940298e-11, -1.1555706849658038e-11, 1.6320809856996818e-12,
    -2.3523818528457165e-13, 3.4472896193738514e-14, -5.108251173282732e-15, 7.599808077639772e-16, -1.1258356152048524e-16,
    1.6459560231128883e-17, -2.352887221182421e-18, 3.256336782801012e-19, -4.3131854765040385e-20, 5.382718002686463e-21,
    -6.166192153789911e-22, 6.134523808738377e-23, -4.526087724938854e-24, 0.0, 0.0,
    0.0, 0.0, 0.0, 113.34637577694329, 47.6168833373212,
    1.7177518211077516, -0.04177777199095427, 0.0023033879626388597, -0.00017041156700205848, 1.4798473361596341e-05,
    -1.4249462049543292e-06, 1.4768557831685961e-07, -1.619234692021858e-08, 1.8580159125962593e-09, -2.2160850988313138e-10,
    2.7352833417901098e-11, -3.483221127499528e-12, 4.564594541445552e-13, -6.136798242967704e-14, 8.428228846493633e-15,
    -1.1754512027675875e-15, 1.652269438961887e-16, -2.3206457747222773e-17, 3.2267853105770822e-18, -4.399534031732258e-19,
    5.822744759937344e-20, -7.39395554224047e-21, 8.869029218101055e-22, -9.796161325235602e-23, 9.435758384954437e-24,
    0.0, 0.0, 0.0, 0.0, 0.0,
    7.628619342189548, 0.836116870428124, -0.02301738153553642, 0.0012703635007577775, -8.781628956540864e-05,
    6.811617247232281e-06, -5.671310390811429e-07, 4.9558244529519435e-08, -4.486554869136445e-09, 4.1737572429957245e-10,
    -3.9681141791778883e-11, 3.840796861181564e-12, -3.7742834314539463e-13, 3.757762647820986e-14, -3.78468764111034e-15,
    3.8514221914260644e-16, -3.9564856680364426e-17, 4.100154407474214e-18, -4.2842984502033423e-19, 4.5123880956626844e-20,
    -4.789035238910207e-21, 5.063481625579516e-22, 0.0, 0.0, 0.0,
    0.0, 0.0, 0.0, 0.0, 0.0,
    0.0, 0.0, 236.91565500727523, 76.40128032957317, 2.0871162673184154,
    -0.03821594207661835, 0.0015794398543881815, -8.72491585263275e-05, 5.635049168918968e-06, -4.0188891729429026e-07,
    3.071304300326241e-08, -2.47048540408037e-09, 2.0676746371919543e-10, -1.7865324294833405e-11, 1.5846746811263977e-12,
    -1.4370909827087855e-13, 1.3283030092524014e-14, -1.248374261476607e-15, 1.1907564522928782e-16, -1.1510713771268601e-17,
    1.1263973347369511e-18, -1.1148412272171568e-19, 1.1151665147007995e-20, -1.1153865410520773e-21, 0.0,
    0.0, 0.0, 0.0, 0.0, 0.0,
    0.0, 0.0, 0.0, 0.0,
)
TAIL = (
    1.0, -0.4112335167120566, -1.775686555307336, -29.10455566487738, -1051.765208635606,
    -67238.91989085852, -6711903.766008774, -965011312.2908881, -188909577630.6924, -48314176405622.164,
    -1.5641759327116696e+16, 1.0, 1.2337005501361697, 1.0654119331844014, 9.701518554959128,
    242.71504814667836, 11865.691745445623, 958843.3951441108, 115801357.47490656, 19542370099.726803,
    4392197855056.56, 1268250756252705.2,
)
CENTER = (
    -2.0, 2.0, 7.0, 15.0, 28.0,
    46.0,
)
RADIUS = (
    2.0, 2.0, 3.0, 5.0, 8.0,
    10.0,
)
DEGREE = (
    32, 32, 32, 30, 27,
    22,
)
EX2 = (
    0.5, 0.16666666666666666, 0.041666666666666664, 0.008333333333333333, 0.001388888888888889,
    0.0001984126984126984, 2.48015873015873e-05, 2.7557319223985893e-06, 2.755731922398589e-07, 2.505210838544172e-08,
    2.08767569878681e-09, 1.6059043836821613e-10,
)
GLX = (
    0.9894009349916499, 0.9445750230732326, 0.8656312023878318, 0.755404408355003, 0.6178762444026438,
    0.4580167776572274, 0.2816035507792589, 0.09501250983763744,
)
GLW = (
    0.027152459411754096, 0.062253523938647894, 0.09515851168249279, 0.12462897125553388, 0.14959598881657674,
    0.16915651939500254, 0.18260341504492358, 0.1894506104550685,
)

# Normalized half-order Fermi integrals, j=0 for -1/2 and j=1 for +1/2.
def fd(j: int, x: float) -> float:
    if x < -4.0:
        z: float = exp(x)
        p: float = -z*z
        s: float = z
        for n in range(2, 17):
            k: float = float(n)
            den: float = sqrt(k)
            if j == 1:
                den = k*den
            d: float = s+p/den
            if d == s:
                return d
            s = d
            p = p*(-z)
        return s
    a: float = 0.0
    if x < 56.0:
        i: int = 5
        if x < 0.0:
            i = 0
        elif x < 4.0:
            i = 1
        elif x < 10.0:
            i = 2
        elif x < 20.0:
            i = 3
        elif x < 36.0:
            i = 4
        z0: float = (x-CENTER[i])/RADIUS[i]
        b1: float = 0.0
        b2: float = 0.0
        ofs: int = (2*i+j)*32
        for k0 in range(DEGREE[i]-1, 0, -1):
            d0: float = COEFF[ofs+k0]+(2.0*z0*b1-b2)
            b2 = b1
            b1 = d0
        a = COEFF[ofs]+(z0*b1-b2)
        if x <= 48.0:
            return a
    inv: float = (1.0/x)/x
    b: float = 0.0
    for k1 in range(10, -1, -1):
        b = TAIL[11*j+k1]+inv*b
    pref: float = 1.1283791670955126*sqrt(x)
    if j == 1:
        pref = 0.7522527780636751*(x*sqrt(x))
    b = b*pref
    if x >= 56.0:
        return b
    z1: float = 0.125*(x-48.0)
    w: float = z1*(z1*z1)*(10.0+z1*(-15.0+6.0*z1))
    return a+w*(b-a)

# Safeguarded Newton in dimensionless chemical potential.
def inv_half(u: float) -> float:
    lx: float = log(u)
    big: float = exp(0.6666666666666666*(lx+0.2846828704729192))
    lo: float = lx-2.0
    hi: float = 4.0+1.25*big
    x: float = lx if u < 1.0 else big
    for i in range(81):
        err: float = fd(1,x)-u
        if err < 0.0:
            lo = x
        if err > 0.0:
            hi = x
        trial: float = x-err/fd(0,x)
        if err == 0.0 or trial == x or i == 80:
            return x
        mid: float = lo+0.5*(hi-lo)
        if mid == lo or mid == hi:
            return lo if abs(fd(1,lo)-u) < abs(fd(1,hi)-u) else hi
        x = trial if trial > lo and trial < hi else mid
    return x

# Complete-ionization equilibrium with dimensionless midgap chemical potential.
def charge(x: float, mid: float, na: float, nd: float) -> float:
    n: float = 2.8e19*fd(1,x-mid)
    p: float = 1.04e19*fd(1,-(x+mid))
    return (p-n)+(nd-na)

def neutrality(na: float, nd: float) -> float:
    vt: float = VT
    gap: float = 1.17-(4.73e-4*300.0)*(300.0/936.0)
    mid: float = (0.5*gap)/vt
    hi: float = mid+200.0
    lo: float = -hi
    x: float = 0.0
    for i in range(76):
        x = lo+0.5*(hi-lo)
        q: float = charge(x,mid,na,nd)
        if q == 0.0:
            break
        if x == lo or x == hi or i == 75:
            x = lo if abs(charge(lo,mid,na,nd)) < abs(charge(hi,mid,na,nd)) else hi
            break
        if q > 0.0:
            lo = x
        else:
            hi = x
    return 0.5*gap+x*vt

def band_state(i: int, h: U) -> U:
    eta: float = -75.12300389796217+float(i)*0.003013117186723147
    u: float = fd(1,eta)
    eta0: float = inv_half(u)
    nd: float = exp((12.123+float(i % 5000)*0.001648)*2.302585092994046)
    ef: float = neutrality(0.27*nd,nd)
    return mix_hash(mix_hash(mix_hash(h,log(u)*1e5),eta0*1e5),ef*1e6)

def band_work(n: int) -> U:
    h: U = 2166136261
    for i in range(n):
        h = band_state(i,h)
    return h

# MOS Poisson-Boltzmann response, including the analytic flat-band limit.
def exprel2(x: float) -> float:
    if abs(x) < 0.25:
        p: float = 1.1470745597729725e-11
        for i in range(11,-1,-1):
            p = EX2[i]+x*p
        return p
    return ((exp(x)-1.0)-x)/(x*x)

def exprel(x: float) -> float:
    return 1.0+x*exprel2(x) if abs(x) < 0.25 else (exp(x)-1.0)/x

def weighted(x: float, w: float) -> float:
    return w*(w*x)

def field(u: float, w: float) -> float:
    return sqrt(exprel2(-u)+weighted(exprel2(u),w))

def surface(v: float, g: float, w: float) -> float:
    if v == 0.0:
        return 0.0
    lo: float = min(0.0,v)
    hi: float = max(0.0,v)
    radius: float = v if v > 0.0 and w == 0.0 else 2.0+2.0*log1p(abs(v)/(g if v < 0.0 else g*w))
    u: float = min(max(v/(1.0+g*field(0.0,w)),-radius),radius)
    for i in range(321):
        z: float = field(u,w)
        e: float = u*(1.0+g*z)-v
        du: float = e/(1.0+g*((exprel(-u)+weighted(exprel(u),w))/(2.0*z)))
        nxt: float = u-du
        if nxt == u or e == 0.0 or i == 320:
            return u
        if e < 0.0:
            lo = u
        if e > 0.0:
            hi = u
        if nxt > lo and nxt < hi:
            u = nxt
        else:
            mid: float = lo+0.5*(hi-lo)
            if mid == lo or mid == hi:
                return mid if abs(mid*(1.0+g*field(mid,w))-v) < abs(e) else u
            u = mid
    return u

def sheet_sample(v: float, g: float, w: float, y: float) -> float:
    local: float = w*exp(-0.5*y)
    u: float = surface(v,g,local)
    e: float = (w*w)*exp(u-y)
    dep: float = u+exp(-u)
    return e/(sqrt(dep)+sqrt(dep+e))

def mosfet(vg: float, vd: float) -> float:
    vt: float = VT
    if vd == 0.0:
        return 0.0
    ri: float = 1e-6
    p: float = 1e16*(0.5+sqrt(0.25+ri*ri))
    w: float = 1e10/p
    c: float = 3.453133246992e-13/5e-7
    s: float = sqrt(3.31951764145148e-31*(p*vt))
    g: float = s/(vt*c)
    v: float = (vg+0.1)/vt
    d: float = vd/vt
    a: float = 0.0
    sum0: float = 0.0
    tmp: Mut = zeroes(8)
    while a < d:
        b: float = min(d,a+8.0)
        h: float = 0.5*(b-a)
        mid: float = a+h
        for k in range(8):
            dx: float = h*GLX[k]
            tmp[k] = GLW[k]*(sheet_sample(v,g,w,mid-dx)+sheet_sample(v,g,w,mid+dx))
        z: float = ((tmp[0]+tmp[1])+(tmp[2]+tmp[3]))+((tmp[4]+tmp[5])+(tmp[6]+tmp[7]))
        sum0 = sum0+h*z
        a = b
    return ((0.001/0.0001)*(450.0*vt))*(s*sum0)

def mos_work(n: int) -> U:
    h: U = 2166136261
    for i in range(n):
        vg: float = -0.29+float(i//100)*0.0173
        vd: float = float(i%100)*0.0123
        h = mix_hash(h,mosfet(vg,vd)*1e10)
    return h

# Mixed finite-volume SG equations: five lanes per node, with a five-lane pivot half-band.
def bern(x: float) -> float:
    if x < 0.0625:
        z: float = x*x
        return (1.0-0.5*x)+z*(0.08333333333333333+z*(-0.001388888888888889+z*(3.306878306878307e-5+z*(-8.267195767195768e-7+z*2.08767569878681e-8))))
    return (x*exp(-x))/(-expm1(-x))

def face_weights(d: float, xa: float, ya: float, xb: float, yb: float, out: Mut) -> None:
    x: float = abs(d)
    b: float = bern(x)
    w: float = b+x
    k: float = x*x
    t: float = 0.5+x*(-0.08333333333333333+k*(0.001388888888888889+k*(-3.306878306878307e-5+k*(8.267195767195768e-7+k*(-2.08767569878681e-8+k*5.284190138687493e-10))))) if x < 0.25 else (1.0-b)/x
    out[0] = (xa if d >= 0.0 else ya)*w
    out[1] = (1.0/3.0)*((yb if d >= 0.0 else xb)*w)
    out[2] = t if d >= 0.0 else 1.0-t

def node(s: Vec, off: int, v: float, ev: float, drive: float, o: Mut) -> None:
    u: float = s[off+1]
    w: float = s[off+2]
    a: float = NI*exp(s[off])
    b: float = NI*exp(v-s[off])
    n: float = a*(1.0+u)
    p: float = b*(1.0+w)
    den: float = LIFE*(n+NI)+LIFE*(p+NI)
    scale: float = RATE/den
    excess: float = drive+ev*((u+w)+u*w) if abs(v) < 0.25 else ev*((1.0+u)*(1.0+w))-1.0
    rr: float = scale*excess
    q: float = rr/den
    o[0] = a
    o[1] = b
    o[2] = n
    o[3] = p
    o[4] = rr
    o[5] = q*(LIFE*p-LIFE*n)
    o[6] = (scale*ev)*(1.0+w)-q*(LIFE*a)
    o[7] = (scale*ev)*(1.0+u)-q*(LIFE*b)

def pr(s: Vec, x: Vec, j: int) -> float:
    dop: float = -1.0 if j < 250 else 1.0
    return ((s[j]-s[j-5])-(s[j+5]-s[j]))+K0*((x[2]-x[3])-dop)

def slot(i: int, j: int) -> int:
    return i*17+5+j-i

def rhs(i: int) -> int:
    return i*17+16

def setm(a: Mut, i: int, j: int, v: float) -> None:
    a[slot(i,j)] = v

# Fill and certify against the same analytic equations. Return true when no update is needed.
def assemble(s: Vec, v: float, a: Mut) -> bool:
    ev: float = exp(v)
    drive: float = expm1(v)
    x: Mut = zeroes(8)
    y: Mut = zeroes(8)
    f: Mut = zeroes(3)
    poisson: float = 0.0
    sg: float = 0.0
    cont: float = 0.0
    im: float = 1e-260
    node(s,0,v,ev,drive,x)
    for j in range(0,505,5):
        if j == 0 or j == 500:
            setm(a,j,j,1.0)
            setm(a,j+1,j+1,1.0)
            setm(a,j+2,j+2,1.0)
        if j == 500:
            setm(a,j+3,j+3,1.0)
            setm(a,j+4,j+4,1.0)
            break
        node(s,j+5,v,ev,drive,y)
        face_weights(s[j+5]-s[j],x[0],y[0],x[1],y[1],f)
        n: float = s[j+3]
        t: float = s[j+4]
        a1: float = f[0]*(s[j+6]-s[j+1])
        a2: float = f[1]*(s[j+2]-s[j+7])
        r1: float = a1-n
        r2: float = a2+(n-t)
        a[rhs(j+3)] = r1
        a[rhs(j+4)] = r2
        sg = max(sg,max(abs(r1),abs(r2)))
        im = max(im,max(abs(n),abs(t-n)))
        s1: float = f[2]
        s2: float = 1.0-s1
        setm(a,j+3,j,s2*(-a1))
        setm(a,j+3,j+1,f[0])
        setm(a,j+3,j+3,1.0)
        setm(a,j+3,j+5,s1*(-a1))
        setm(a,j+3,j+6,-f[0])
        setm(a,j+4,j,s1*a2)
        setm(a,j+4,j+2,-f[1])
        setm(a,j+4,j+3,-1.0)
        setm(a,j+4,j+4,1.0)
        setm(a,j+4,j+5,s2*a2)
        setm(a,j+4,j+7,f[1])
        if j > 0:
            p0: float = pr(s,x,j)
            c1: float = x[4]+(s[j-2]-n)
            c2: float = s[j-1]-t
            poisson = max(poisson,abs(p0))
            cont = max(cont,max(abs(c1),abs(c2)))
            a[rhs(j)] = -p0
            setm(a,j,j-5,-1.0)
            setm(a,j,j,2.0+K0*(x[2]+x[3]))
            setm(a,j,j+1,K0*x[0])
            setm(a,j,j+2,-K0*x[1])
            setm(a,j,j+5,-1.0)
            a[rhs(j+1)] = c1
            setm(a,j+1,j-2,-1.0)
            setm(a,j+1,j,-x[5])
            setm(a,j+1,j+1,-x[6])
            setm(a,j+1,j+2,-x[7])
            setm(a,j+1,j+3,1.0)
            a[rhs(j+2)] = c2
            setm(a,j+2,j-1,-1.0)
            setm(a,j+2,j+4,1.0)
        for k in range(8):
            x[k] = y[k]
    return poisson <= 9e-13 and sg <= 2e-10*im and cont <= 7.5e-12*im

# Scalar pivoted band LU, with fixed workspace (no dense solve or BLAS substitution).
def factor(a: Mut, d: Mut) -> None:
    for j in range(505):
        lo: int = min(j+5,504)
        hi: int = min(j+10,504)
        p: int = j
        mag: float = abs(a[slot(j,j)])
        for i in range(j+1,lo+1):
            val: float = abs(a[slot(i,j)])
            if val > mag:
                p = i
                mag = val
        diag: float = a[slot(p,j)]
        assert diag != 0.0 and isfinite(diag)
        if p != j:
            t: float = a[rhs(j)]
            a[rhs(j)] = a[rhs(p)]
            a[rhs(p)] = t
            for k in range(j,hi+1):
                tj: int = slot(j,k)
                tk: int = slot(p,k)
                t = a[tj]
                a[tj] = a[tk]
                a[tk] = t
        for i0 in range(j+1,lo+1):
            x: float = a[slot(i0,j)]
            if x != 0.0:
                f: float = x/diag
                a[rhs(i0)] = a[rhs(i0)]-f*a[rhs(j)]
                for k0 in range(j+1,hi+1):
                    ix: int = slot(i0,k0)
                    a[ix] = a[ix]-f*a[slot(j,k0)]
    for j0 in range(504,-1,-1):
        b: float = a[rhs(j0)]
        for k1 in range(j0+1,min(j0+10,504)+1):
            b = b-a[slot(j0,k1)]*d[k1]
        d[j0] = b/a[slot(j0,j0)]

# Unbiased, decoupled tridiagonal Poisson with fixed Slotboom offsets.
def equilibrium(s: Mut) -> None:
    cp: Mut = zeroes(101)
    y: Mut = zeroes(101)
    scale: float = CONTACT
    for i in range(101):
        s[5*i] = -scale+(float(i)/100.0)*(2.0*scale)
        for k in range(1,5):
            s[5*i+k] = 0.0
    s[500] = scale
    for i0 in range(81):
        pmax: float = 0.0
        for i1 in range(1,100):
            j: int = 5*i1
            n: float = NI*exp(s[j])
            p: float = NI*exp(-s[j])
            dop: float = -1.0 if j < 250 else 1.0
            val: float = ((s[j]-s[j-5])-(s[j+5]-s[j]))+K0*((n-p)-dop)
            pmax = max(pmax,abs(val))
            d: float = 1.0/((2.0+K0*(n+p))-cp[i1-1])
            cp[i1] = d
            y[i1] = d*(y[i1-1]-val)
        if pmax <= 9e-13:
            return
        v: float = 0.0
        for i2 in range(99,0,-1):
            v = y[i2]+v*cp[i2]
            s[5*i2] = s[5*i2]+max(-2.0,min(2.0,v))
    assert False

# Warm-start one thermal bias step, applying the exact neutral contact displacements.
def bias_step(s: Mut, old: float, v: float, mat: Mut, corr: Mut) -> None:
    p: float = expm1(-old)
    jump: float = expm1(-v)
    gain: float = 0.0 if p == 0.0 else jump/p
    for i in range(101):
        j: int = 5*i
        s[j] = s[j]+(float(100-i)/100.0)*(v-old)
        s[j+1] = max(-0.99999999999,gain*s[j+1])
        s[j+2] = max(-0.99999999999,gain*s[j+2])
        s[j+3] = gain*s[j+3]
        s[j+4] = gain*s[j+4]
    s[0] = -CONTACT+v
    s[500] = CONTACT
    s[1] = jump
    s[2] = 0.0
    s[501] = 0.0
    s[502] = jump
    for it in range(81):
        for j0 in range(8585):
            mat[j0] = 0.0
        if assemble(s,v,mat):
            return
        factor(mat,corr)
        damp: float = 1.0
        for j1 in range(0,505,5):
            dp: float = abs(corr[j1])
            if dp > 2.0:
                damp = min(damp,2.0/dp)
            for k in range(j1+1,j1+3):
                if corr[k] < 0.0:
                    damp = min(damp,(0.95*(1.0+s[k]))/(-corr[k]))
        for kk in range(505):
            s[kk] = s[kk]+damp*corr[kk]
    assert False

# Solve 25 targets in the given order; a crossing through zero restarts at zero-current equilibrium.
def dd_work(n: int) -> U:
    s: Mut = zeroes(505)
    mat: Mut = zeroes(8585)
    corr: Mut = zeroes(505)
    equilibrium(s)
    old: float = 0.0
    h: U = 2166136261
    for i in range(n):
        v: float = (float(i-12)*0.02)/VT
        if v == 0.0:
            equilibrium(s)
            old = 0.0
        while v != old:
            dx: float = v-old
            q: float = v if abs(dx) <= 2.0 else old+(2.0 if dx > 0.0 else -2.0)
            bias_step(s,old,q,mat,corr)
            old = q
        sum0: float = 0.0
        for j in range(4,500,5):
            sum0 = sum0+s[j]
        h = mix_hash(h,(AMP*(sum0/100.0))*1e8)
    return h

if __name__ == '__main__':
    starts, sums = [], []
    for f,n in [(dd_work,25),(mos_work,10000),(band_work,50000)]:
        t = perf_counter_ns()
        sums.append(f(n))
        starts.append(perf_counter_ns()-t)
    print(*starts,*sums)
