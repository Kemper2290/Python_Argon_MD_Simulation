import numpy as np
from matplotlib import pyplot as plt
import math
import pandas as pd


xlist = []
ylistpos = []
ylistneg = []
# i     = 0
n     = 5
sig = 3.4e-10
d     = (1.2)*sig                                                              # d = distance between atoms
eps   = 1.657e-21
box   = 1.0e-8
box2  = 5.0e-9
m     = 6.634e-26
M     = (3*n*(n-1)+1)*m
kb    = 1.381e-23
dt     = 0.5e-16

def init_lattice():
    
    global r
    
    i=0
    while i <= (n-1):
        y = (math.sqrt(3)*i*d/2)                                               # Obtaining y-coordinates
        ylistpos.append(y)                                                     # Writing y-coordinates into ylist
        j = 0
        if y != 0:
            ylistneg.append(-1*y)
        while j < (2*n-1-i):
            x = ((-(2*n-i-2)*d)/2 + j*d)
            xlist.append(x)
            j = j + 1
        i = i + 1
    
    xarr    = np.asarray(xlist)                                                # Transforming xlist into an array of x-coordinates
    xarr1   = xarr[:9,]
    xarr2   = xarr[9:17,]
    xarr3   = xarr[17:24,]
    xarr4   = xarr[24:30,]
    xarr5   = xarr[30:,]
    yarrpos = np.asarray(ylistpos)                                             # Transforming ylist into an array of positive y-coordinates
    yarrneg = np.asarray(ylistneg)                                             # Transforming ylist into an array of negative y-coordinates
    
    yrepposlist = []
    
    for i in range(len(yarrpos)):
        yreppos = np.repeat(yarrpos[i,], ((2*n - 1 - i)))                      # Repeating pos y-coordinates to produce substantial y-coordinates for required vertices
        yrepposlist.append(yreppos)
    
    comb1 = np.vstack((xarr1,yrepposlist[0])).T
    comb2 = np.vstack((xarr2,yrepposlist[1])).T
    comb3 = np.vstack((xarr3,yrepposlist[2])).T
    comb4 = np.vstack((xarr4,yrepposlist[3])).T
    comb5 = np.vstack((xarr5,yrepposlist[4])).T
    
    yrepneglist = []
    
    for i in range(len(yarrneg)):
        yrepneg = np.repeat(yarrneg[i,], ((2*n - 2 - i)))                      # Repeating neg y-coordinates to produce substantial y-coordinates for required vertices
        yrepneglist.append(yrepneg)
    
    comb6 = np.vstack((xarr2,yrepneglist[0])).T
    comb7 = np.vstack((xarr3,yrepneglist[1])).T
    comb8 = np.vstack((xarr4,yrepneglist[2])).T
    comb9 = np.vstack((xarr5,yrepneglist[3])).T
        
    finalarray = np.concatenate([comb1,comb2,comb3,comb4,comb5,comb6,comb7,comb8,comb9])
    
    dffinalarray = pd.DataFrame(finalarray)                                    # Transform finalarray into a data frame (table)
    plt.scatter(dffinalarray[0],dffinalarray[1])                               # Plot the data frame
    r = finalarray
    
init_lattice()



# Linear velocities

temp   = 220
v      = np.random.randn ( (3*n*(n-1)+1), 2 )                                  # Unit normal random numbers
v_cm   = np.sum ( v, axis=0) / (3*n*(n-1)+1)                                   # Compute centre of mass velocity
v   = v - v_cm                                                                 # Set net momentum to zero
factor = np.sqrt((2*(3*n*(n-1)+1))*temp*kb/((np.sum(v**2))*m))                 # sqrt of ratio of kinetic energies
v      = factor * v
vel    = np.sqrt(v[:,0]**2 + v[:,1]**2)
velsq  = vel**2
KineticEnergy = .5*m*(np.sum(velsq))
tempk  = KineticEnergy/((3*n*(n-1)+1)*kb)

p_conservedtest = m*np.sum(v, axis=0)





r = r + v*dt                                                                   # Offset position

def init_Force():
    
    global f_init,sumV_init,fij

    # Force Vectors along with Separation Vectors and Total Potential Energy
    f_init = np.zeros_like(r)
    V_init = []
    
    for i in range(3*n*(n-1)):
        for j in range(i+1, 3*n*(n-1)+1):
            rij       = r[[i],:]-r[[j],:]
            rij       = rij - box*np.rint(rij/box)
            rij_sq    = np.sum(rij**2)
            sr2       = sig**2 / rij_sq                                        
            sr6       = sr2 ** 3
            sr12      = sr6 ** 2
            pot       = (sr12-sr6)
            V_init.append(4*eps*pot)
            vir       = pot + sr12                                             # LJ pair virial
            fij       = 24*eps* (rij * vir * sr2 / sig**2)                     # LJ pair forces
            f_init[[i],:]    = f_init[[i],:] + fij
            f_init[[j],:] = f_init[[j],:] - fij
    

init_Force()




def New_Temperature():
    global velocityx,velocityy,velocity,SumVelocity,KineticEnergy2,NewTemp
    
    velocityx  = (rxnew - rxold)/(2*dt)
    velocityy  = (rynew - ryold)/(2*dt)
    velocity   = np.sqrt(velocityx**2 + velocityy**2)
    Velocitysq = velocity**2
    KineticEnergy2 = .5*m*(np.sum(Velocitysq))
    NewTemp = KineticEnergy2/((3*n*(n-1)+1)*kb)

def init_Verlet():
    
    global rnew,rxold,ryold,rxnow,rynow,rxnew,rynew
    
    # Verlet Algorithm for Positions at t + dt and t - dt
    
    rxold  = r[:,0] - v[:,0]*dt
    ryold  = r[:,1] - v[:,1]*dt
    rxnow  = r[:,0]
    rynow  = r[:,1]
    rxnew  = np.zeros_like(r[:,0])
    rynew  = np.zeros_like(r[:,1])
    dtsq   = dt**2
    rnew   = np.zeros_like(r[:,:])

    for i in range(3*n*(n-1)+1):
         rxnew[i]  = 2*rxnow[i] - rxold[i] + dtsq*f_init[i,0]/m
         rynew[i]  = 2*rynow[i] - ryold[i] + dtsq*f_init[i,1]/m
         rnew[i,0] = rxnew[i]
         rnew[i,1] = rynew[i]
         
    dfrnew = pd.DataFrame(rnew)
    plt.scatter(dfrnew[0],dfrnew[1])
    
init_Verlet()
New_Temperature()

#Scaling velocities and positions

rxnow1 = rxnow
rynow1 = rynow
rxold1 = rxold
ryold1 = ryold

    
a = np.sqrt(temp/NewTemp)
vx           = (rxnew - rxold1)/(2*dt)
vy           = (rynew - ryold1)/(2*dt)
rxnew1       = rxnew + vx*(a-1)*dt  
rynew1       = rynew + vy*(a-1)*dt
vx           = a*(rxnew - rxold1)/(2*dt)
vy           = a*(rynew - ryold1)/(2*dt)
rxold1  = rxnow1
ryold1  = rynow1
for i in range(3*n*(n-1)+1):
    if (rxnew1[i] > box2):
        rxnew1[i] = rxnew1[i] - box
        rxold1[i] = rxold1[i] - box
    elif (rxnew1[i] < -1*box2):
        rxnew1[i] = rxnew1[i] + box
        rxold1[i] = rxold1[i] + box
    else:
        rxnew1[i] = rxnew1[i]
        rxold1[i] = rxold1[i]
    if (rynew1[i] > box2):
        rynew1[i] = rynew1[i] - box
        ryold1[i] = ryold1[i] - box
    elif (rynew1[i] < -1*box2):
        rynew1[i] = rynew1[i] + box
        ryold1[i] = ryold1[i] + box
    else:
        rynew1[i] = rynew1[i]
        ryold1[i] = ryold1[i]
velocitytest   = np.sqrt(vx**2 + vy**2)
Velocitysqtest = velocitytest**2
KineticEnergy2test = .5*m*(np.sum(Velocitysqtest))
NewTemptest = KineticEnergy2test/((3*n*(n-1)+1)*kb)
rxnow1  = rxnew1
rynow1  = rynew1
rnew3   = np.vstack((rxnew1,rynew1)).T



dfV=pd.DataFrame()
dfKE=pd.DataFrame()




NewTemp1 = []

frames = []

z = 0
N = 50046
while z < N:



    # Force Vectors along with Separation Vectors and Total Potential Energy
    f = np.zeros_like(r)
    V = [] 
    
    for i in range(3*n*(n-1)):
        rnewij       = rnew3[i,:]-rnew3[i+1:,:]
        rnewij       = rnewij - box*np.rint(rnewij/box)
        rnewij_sq    = np.sum(rnewij**2,axis=1)
        sr2       = sig**2 / rnewij_sq # in sigma=1 units
        sr6       = sr2 ** 3
        sr12      = sr6 ** 2
        pot       = (sr12-sr6)
        V.append(4*eps*pot)
        vir       = pot + sr12 # LJ pair virial
        fij       = 24*eps*(vir * sr2 / sig**2) # LJ scalar part of forces
        fij       = rnewij * fij[:,np.newaxis] # LJ pair forces
        f[i,:]    = f[i,:] + np.sum(fij,axis=0)
        f[i+1:,:] = f[i+1:,:] - fij
    
    Varr = np.concatenate(V,axis=0)
    sumV = sum(Varr) #Total Potential Energy of the System
    dfsumV=pd.DataFrame([{'PE':sumV}])
    dfV=dfV.append(dfsumV,ignore_index=True)
    
    
    rxnew2 = np.zeros_like(rxnew1)
    rynew2 = np.zeros_like(rynew1)
    rxold2 = np.zeros_like(rxnew1)
    ryold2 = np.zeros_like(rynew1)
    rxnow2 = np.zeros_like(rxnew1)
    rynow2 = np.zeros_like(rynew1)
    vx     = np.zeros_like(rxnew1)       
    vy     = np.zeros_like(rynew1)
        
    
    
        
    # Verlet Algorithm for Positions at t + dt and t - dt
      
    dtsq   =   dt**2
    
    
    for i in range(3*n*(n-1)+1):
         rxnew2[i]  = 2*rxnow1[i] - rxold1[i] + dtsq*f[i,0]/m
         rynew2[i]  = 2*rynow1[i] - ryold1[i] + dtsq*f[i,1]/m
         vx[i]      = (rxnew2[i] - rxold1[i])/(2*dt)  
         vy[i]      = (rynew2[i] - ryold1[i])/(2*dt)
         rxold1[i]     = rxnow1[i]
         ryold1[i]     = rynow1[i]
         if (rxnew2[i] > box2):
             rxnew2[i] = rxnew2[i] - box
             rxold1[i] = rxold1[i] - box
         elif (rxnew2[i] < -1*box2):
             rxnew2[i] = rxnew2[i] + box
             rxold1[i] = rxold1[i] + box
         else:
             rxnew2[i] = rxnew2[i]
             rxold1[i] = rxold1[i]
         if (rynew2[i] > box2):
             rynew2[i] = rynew2[i] - box
             ryold1[i] = ryold1[i] - box
         elif (rynew2[i] < -1*box2):
             rynew2[i] = rynew2[i] + box
             ryold1[i] = ryold1[i] + box
         else:
             rynew2[i] = rynew2[i]
             ryold1[i] = ryold1[i]
         rxnow1[i]     = rxnew2[i]
         rynow1[i]     = rynew2[i]
    rnew3   = np.vstack((rxnow1,rynow1)).T
    
    # New Temperature for scaling    
    velocity1   = np.sqrt(vx**2 + vy**2)
    Velocitysq1 = velocity1**2
    KineticEnergy21 = .5*m*(np.sum(Velocitysq1))
    NewTemp1.append(KineticEnergy21/((3*n*(n-1)+1)*kb))

    
    
    
    carr = np.asarray([['b'],['r']])
    carr2 = np.repeat(carr,[1,3*n*(n-1)],axis=0)
    carrdf=pd.DataFrame(carr2)
    if z % 4004 == 0:
        dfKineticEnergy2test2=pd.DataFrame([{'KE':KineticEnergy21}])
        dfKE=dfKE.append(dfKineticEnergy2test2,ignore_index=True)
        dfrnew3 = pd.DataFrame(rnew3)
        fig1 = plt.figure()
        plt.scatter(dfrnew3[0]/(1e-9),dfrnew3[1]/(1e-9),c=carrdf[0])
        plt.xlabel('Distance (nm)', fontname='arial', fontsize=14)
        plt.ylabel('Distance (nm)', fontname='arial', fontsize=14)
        plt.xticks([-5,-4,-3,-2,-1,0,1,2,3,4,5], fontname='arial', fontsize=12)
        plt.yticks([-5,-4,-3,-2,-1,0,1,2,3,4,5], fontname='arial', fontsize=12)
        plt.xlim(-5,5)
        plt.ylim(-5,5)
        fig1.savefig('61 @ 220K_equil{}.png'.format(z/4004), bbox_inches='tight', dpi=100)
        plt.show()
        z = z + 1
    elif z % 1000 == 0:
        NewTemp1arr = np.asarray(NewTemp1[(z-99):])
        NewTemp1avg = (sum(NewTemp1arr))/(100)
        a = np.sqrt(temp/NewTemp1avg)
        print(z)
        print(NewTemp1avg)
        print(a)   
        
        rxnew1      = rxnew2 + vx*(a-1)*dt  
        rynew1      = rynew2 + vy*(a-1)*dt
        vx          = a*vx
        vy          = a*vy
        for i in range(3*n*(n-1)+1):
            if (rxnew1[i] > box2):
                rxnew1[i] = rxnew1[i] - box
                rxold1[i] = rxold1[i] - box
            elif (rxnew1[i] < -1*box2):
                rxnew1[i] = rxnew1[i] + box
                rxold1[i] = rxold1[i] + box
            else:
                rxnew1[i] = rxnew1[i]
                rxold1[i] = rxold1[i]
            if (rynew1[i] > box2):
                rynew1[i] = rynew1[i] - box
                ryold1[i] = ryold1[i] - box
            elif (rynew1[i] < -1*box2):
                rynew1[i] = rynew1[i] + box
                ryold1[i] = ryold1[i] + box
            else:
                rynew1[i] = rynew1[i]
                ryold1[i] = ryold1[i]
        velocitytest2   = np.sqrt(vx**2 + vy**2)
        Velocitysqtest2 = velocitytest2**2
        KineticEnergy2test2 = .5*m*(np.sum(Velocitysqtest2))
        NewTemptest2 = KineticEnergy2test2/((3*n*(n-1)+1)*kb)
        rxnow1  = rxnew1
        rynow1  = rynew1
        rnew3   = np.vstack((rxnew1,rynew1)).T
        dfKineticEnergy2test2=pd.DataFrame([{'KE':KineticEnergy2test2}])
        dfKE=dfKE.append(dfKineticEnergy2test2,ignore_index=True)
        z = z + 1
    else:
        dfKineticEnergy2test2=pd.DataFrame([{'KE':KineticEnergy21}])
        dfKE=dfKE.append(dfKineticEnergy2test2,ignore_index=True)
        z = z + 1


z = 0
N = 750001
while z < N:



    # Force Vectors along with Separation Vectors and Total Potential Energy
    f = np.zeros_like(r)
    V = [] 
    
    for i in range(3*n*(n-1)):
        rnewij       = rnew3[i,:]-rnew3[i+1:,:] 
        rnewij_sq    = np.sum(rnewij**2,axis=1)
        sr2       = sig**2 / rnewij_sq # in sigma=1 units
        sr6       = sr2 ** 3
        sr12      = sr6 ** 2
        pot       = (sr12-sr6)
        V.append(4*eps*pot)
        vir       = pot + sr12 # LJ pair virial
        fij       = 24*eps*(vir * sr2 / sig**2) # LJ scalar part of forces
        fij       = rnewij * fij[:,np.newaxis] # LJ pair forces
        f[i,:]    = f[i,:] + np.sum(fij,axis=0)
        f[i+1:,:] = f[i+1:,:] - fij
    
    Varr = np.concatenate(V,axis=0)
    sumV = sum(Varr) #Total Potential Energy of the System
    dfsumV=pd.DataFrame([{'PE':sumV}])
    dfV=dfV.append(dfsumV,ignore_index=True)
    
    
    rxnew2 = np.zeros_like(rxnew1)
    rynew2 = np.zeros_like(rynew1)
    rxold2 = np.zeros_like(rxnew1)
    ryold2 = np.zeros_like(rynew1)
    rxnow2 = np.zeros_like(rxnew1)
    rynow2 = np.zeros_like(rynew1)
    vx     = np.zeros_like(rxnew1)       
    vy     = np.zeros_like(rynew1)
        
    
    
        
    # Verlet Algorithm for Positions at t + dt and t - dt
      
    dtsq   =   dt**2
    
    
    for i in range(3*n*(n-1)+1):
         rxnew2[i]  = 2*rxnow1[i] - rxold1[i] + dtsq*f[i,0]/m
         rynew2[i]  = 2*rynow1[i] - ryold1[i] + dtsq*f[i,1]/m
         vx[i]      = (rxnew2[i] - rxold1[i])/(2*dt)  
         vy[i]      = (rynew2[i] - ryold1[i])/(2*dt)
         rxold1[i]     = rxnow1[i]
         ryold1[i]     = rynow1[i]
         if (rxnew2[i] > box2):
             rxnew2[i] = rxnew2[i] - box
             rxold1[i] = rxold1[i] - box
         elif (rxnew2[i] < -1*box2):
             rxnew2[i] = rxnew2[i] + box
             rxold1[i] = rxold1[i] + box
         else:
             rxnew2[i] = rxnew2[i]
             rxold1[i] = rxold1[i]
         if (rynew2[i] > box2):
             rynew2[i] = rynew2[i] - box
             ryold1[i] = ryold1[i] - box
         elif (rynew2[i] < -1*box2):
             rynew2[i] = rynew2[i] + box
             ryold1[i] = ryold1[i] + box
         else:
             rynew2[i] = rynew2[i]
             ryold1[i] = ryold1[i]
         rxnow1[i]     = rxnew2[i]
         rynow1[i]     = rynew2[i]
    rnew3   = np.vstack((rxnow1,rynow1)).T
    
    # New Temperature for scaling    
    velocity1   = np.sqrt(vx**2 + vy**2)
    Velocitysq1 = velocity1**2
    KineticEnergy21 = .5*m*(np.sum(Velocitysq1))
    NewTemp1.append(KineticEnergy21/((3*n*(n-1)+1)*kb))

    
    
    
    carr = np.asarray([['b'],['r']])
    carr2 = np.repeat(carr,[1,3*n*(n-1)],axis=0)
    carrdf=pd.DataFrame(carr2)
    if z % 2500 == 0:
        dfKineticEnergy2test2=pd.DataFrame([{'KE':KineticEnergy21}])
        dfKE=dfKE.append(dfKineticEnergy2test2,ignore_index=True)
        dfrnew3 = pd.DataFrame(rnew3)
        fig2 = plt.figure()
        plt.scatter(dfrnew3[0]/(1e-9),dfrnew3[1]/(1e-9),c=carrdf[0])
        plt.xlabel('Distance (nm)', fontname='arial', fontsize=14)
        plt.ylabel('Distance (nm)', fontname='arial', fontsize=14)
        plt.xticks([-5,-4,-3,-2,-1,0,1,2,3,4,5], fontname='arial', fontsize=12)
        plt.yticks([-5,-4,-3,-2,-1,0,1,2,3,4,5], fontname='arial', fontsize=12)
        plt.xlim(-5,5)
        plt.ylim(-5,5)
        fig2.savefig('61 @ 220K_prod{}.png'.format(z/2500), bbox_inches='tight', dpi=100)
        plt.show()
        z = z + 1
    else:
        dfKineticEnergy2test2=pd.DataFrame([{'KE':KineticEnergy21}])
        dfKE=dfKE.append(dfKineticEnergy2test2,ignore_index=True)
        z = z + 1
       
fig3 = plt.figure()
plt.scatter(dfKE.index/(1e4),dfKE['KE']/(1e-18),c='r', s=0.1, label='Kinetic Energy')
plt.scatter(dfV.index/(1e4),dfV['PE']/(1e-18),c='b', s=0.1, label ='Potential Energy')
dfE=pd.DataFrame(dfKE['KE'] + dfV['PE'])
plt.scatter(dfE.index/(1e4),dfE[0]/(1e-18),c='black', s=0.1, label ='Total Energy')
plt.legend(markerscale=20)
plt.xlabel('Timesteps (Tens of Thousands)', fontname='arial', fontsize=14)
plt.ylabel('Energy (aJ)', fontname='arial', fontsize=14)
plt.xticks(fontname='arial', fontsize=12,)
plt.yticks(fontname='arial', fontsize=12)
plt.xlim(0,45)
plt.ylim(-0.3,0.3)
# fig3.savefig('61 @ 220K_Egraph.png', bbox_inches='tight', dpi=250)
plt.show()

print(dfE.iloc[175000:225000,0].min(),dfE.iloc[175000:225000,0].max())
fig = plt.figure()
plt.scatter(dfE.index[175000:],dfE.iloc[175000:,0]/(1e-24),c='black', s=0.1, label ='TE')
plt.xlabel('Timesteps', fontname='arial', fontsize=14)
plt.ylabel('Energy (aJ)', fontname='arial', fontsize=14)
plt.xticks(fontname='arial', fontsize=12,)
plt.yticks(fontname='arial', fontsize=12)
plt.xlim(175000,225000)
plt.ylim(-25185.2583,-25185.2571)
plt.show()
# fig.savefig('61 @ 220K_TEzoom.png', bbox_inches='tight', dpi=250)




























