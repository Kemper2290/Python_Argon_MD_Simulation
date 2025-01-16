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
d     = (2**(1/6))*sig # d = distance between atoms
eps   = 1.657e-21
eps2 = .1*eps
eps12  = np.sqrt(eps2*eps)
box   = 1.0e-8
box2  = 5.0e-9
m     = 6.634e-26
M     = (3*n*(n-1)+1)*m
kb    = 1.381e-23
dt     = 1e-15
m_topbot=10*m
kconst=1e-9


##################################################################
################    CREATING SLIT PORE #################################
##############################################################################    




i=0
while i <= (n-1):
    y = (math.sqrt(3)*i*d/2) # Obtaining y-coordinates
    ylistpos.append(y) # Writing y-coordinates into ylist
    j = 0
    if y != 0:
        ylistneg.append(-1*y)
    while j < (2*n-1-i):
        x = ((-(2*n-i-2)*d)/2 + j*d)
        xlist.append(x)
        j = j + 1
    i = i + 1

xarr    = np.asarray(xlist) # Transforming xlist into an array of x-coordinates
xarr1   = xarr[:9,]
xarr2   = xarr[9:17,]
xarr3   = xarr[17:24,]
xarr4   = xarr[24:30,]
xarr5   = xarr[30:,]
yarrpos = np.asarray(ylistpos) # Transforming ylist into an array of positive y-coordinates
yarrneg = np.asarray(ylistneg) # Transforming ylist into an array of negative y-coordinates

yrepposlist = []

for i in range(len(yarrpos)):
    yreppos = np.repeat(yarrpos[i,], ((2*n - 1 - i))) # Repeating pos y-coordinates to produce substantial y-coordinates for required vertices
    yrepposlist.append(yreppos)

comb1 = np.vstack((xarr1,yrepposlist[0])).T
comb2 = np.vstack((xarr2,yrepposlist[1])).T
comb3 = np.vstack((xarr3,yrepposlist[2])).T
comb4 = np.vstack((xarr4,yrepposlist[3])).T
comb5 = np.vstack((xarr5,yrepposlist[4])).T

yrepneglist = []

for i in range(len(yarrneg)):
    yrepneg = np.repeat(yarrneg[i,], ((2*n - 2 - i))) # Repeating neg y-coordinates to produce substantial y-coordinates for required vertices
    yrepneglist.append(yrepneg)

comb6 = np.vstack((xarr2,yrepneglist[0])).T
comb7 = np.vstack((xarr3,yrepneglist[1])).T
comb8 = np.vstack((xarr4,yrepneglist[2])).T
comb9 = np.vstack((xarr5,yrepneglist[3])).T
    
finalarray = np.concatenate([comb1,comb2,comb3,comb4,comb5,comb6,comb7,comb8,comb9])

dffinalarray = pd.DataFrame(finalarray) # Transform finalarray into a data frame (table)
plt.scatter(dffinalarray[0],dffinalarray[1]) # Plot the data frame
r = finalarray


##########################################################################

############    section to create slit pore on top and bottom     ################

##########################################################################



numby=round((box)/d)
topslitxy=np.zeros([numby,2])
botslitxy=np.zeros([numby,2])
gapj=0
gaprange=np.linspace((-box2),box2,numby)

for i in range(numby):                                      # create array for x and y and append to topslitxy
    topslitxy[[i],1] = dffinalarray[1].max() + d            # add y value to topslitxiy
    topslitxy[[i],0] = 0 + gaprange[i]                      # create x value for topslitxy
    botslitxy[[i],1] = dffinalarray[1].min() - d            # add y value to botlistxy
    botslitxy[[i],0] = 0 + gaprange[i]                      # add x value to botlistxy

###########################

topbotslitxy=np.concatenate((topslitxy,botslitxy))
slit_r = np.concatenate((r,topslitxy,botslitxy),axis=0)     # combine r array and slit arrays

#############################

dfslit_r = pd.DataFrame(slit_r)                             # making dataframe to plot
plt.scatter(dfslit_r[0],dfslit_r[1])                        # ploting hexagon and slitpore



###############################################################################

########################## Linear velocities     ##############################

###############################################################################


# list of position arrays:::::: r , topbotslitxy, slit_r

# will update topbotslitxy first for force and pos, than
#     move slitr[:61,] and use topbot to force and pos for slitr[62:,] 


#!!!!!!may need to change for consevered linear momentum!!!!!!



# =============================================================================
#                #### r velocity setup ####
# =============================================================================



temp   = 110
v      = np.random.randn ( (3*n*(n-1)+1), 2 )      # Unit normal random numbers
v_cm   = np.sum ( v, axis=0 ) / (3*n*(n-1)+1)      # Compute centre of mass velocity
v      = v - v_cm                                  # Set net momentum to zero
factor = np.sqrt((2*(3*n*(n-1)+1))*temp*kb/((np.sum(v**2))*m)) # sqrt of ratio of kinetic energies
v      = factor * v
vel  = np.sqrt(v[:,0]**2 + v[:,1]**2)
velsq= vel**2
KineticEnergy = .5*m*(np.sum(velsq))
tempk = KineticEnergy/((3*n*(n-1)+1)*kb)

r_origpos= r
r      = r + v*dt # Offset position


# =============================================================================
#              ####  topbot velocity setup  #####
# =============================================================================


temp   = 110
v_topbot      = np.random.randn(len(topbotslitxy), 2 )    # Unit normal random numbers
v_cm_topbot   = np.sum ( v_topbot, axis=0 ) / (len(topbotslitxy))      # Compute centre of mass velocity
v_topbot      = v_topbot - v_cm_topbot                                  # Set net momentum to zero
factor_topbot = np.sqrt(((2*(len(topbotslitxy)))*temp*kb)/((np.sum(v_topbot**2))*m_topbot)) # sqrt of ratio of kinetic energies
v_topbot      = factor_topbot * v_topbot
vel_topbot  = np.sqrt(v_topbot[:,0]**2 + v_topbot[:,1]**2)
velsq_topbot= vel_topbot**2
KineticEnergy_topbot = .5*m_topbot*(np.sum(velsq_topbot))
tempk_topbot = KineticEnergy_topbot/((len(topbotslitxy))*kb)

            

topbotslitxy_origpos = topbotslitxy
topbotslitxy = topbotslitxy + v_topbot*dt


####    Create rslit with combined r and topbotslitxy to have         ####
####         each position with specific mass to start accel of hex   ####


rslit=np.concatenate((r,topbotslitxy),axis=0)           #! combines r(with velocity)
                                                        # and topbotslit(with velocity)

v_rslit= np.concatenate((v,v_topbot))



###############################################################################
#
########################## Init Force pos for rslit     #######################
#  
###############################################################################

rijlist_rslit = []
f_init_rslit=np.zeros_like(rslit)
V_init_rslit= []

for i in range(len(r)-1):
    for j in range(i+1,len(rslit)):
        # print(j)
        # rij_rslit = rslit[[i],:] - rslit[[j],:]
        # rij_rslit = rij_rslit - box*np.rint(rij_rslit/box)
        # rijlist_rslit.append(rij_rslit)
        # rij_sq_rslit    = np.sum(rij_rslit**2)
        if (i <= 59) and (j <=60):     #argon-argon
            rij_rslit = rslit[[i],:] - rslit[[j],:]
            rij_rslit = rij_rslit - box*np.rint(rij_rslit/box)
            rijlist_rslit.append(rij_rslit)
            rij_sq_rslit    = np.sum(rij_rslit**2)
            sr2       = sig**2 / rij_sq_rslit # in sigma=1 units
            sr6       = sr2 ** 3
            sr12      = sr6 ** 2
            pot       = (sr12-sr6)
            V_init_rslit.append(4*eps*pot)
            vir       = pot + sr12 # LJ pair virial
            fij_rslit       = 24*eps* (rij_rslit * vir * sr2 / sig**2) # LJ pair forces
            # print(fij)
            f_init_rslit[[i],:]    = f_init_rslit[[i],:] + fij_rslit
            # print(f_init[[i],:],"thisis finiti",'\n')
            f_init_rslit[[i+1],:] = f_init_rslit[[i+1],:] - fij_rslit
            continue
        
        elif (i <= 59) and (j > 60):           #argon - slitpore   
            
            rij_rslit = rslit[[i],:] - rslit[[j],:]
            rij_rslit = rij_rslit - box*np.rint(rij_rslit/box)
            rijlist_rslit.append(rij_rslit)
            rij_sq_rslit    = np.sum(rij_rslit**2)        
            sr2       = sig**2 / rij_sq_rslit # in sigma=1 units
            sr6       = sr2 ** 3
            sr12      = sr6 ** 2
            pot       = (sr12-sr6)
            V_init_rslit.append(4*eps12*pot)
            vir       = pot + sr12 # LJ pair virial
            fij_rslit       = 24*eps12* (rij_rslit * vir * sr2 / sig**2) # LJ pair forces
            # print(fij)
            f_init_rslit[[i],:]    = f_init_rslit[[i],:] + fij_rslit
            # print(f_init[[i],:],"thisis finiti",'\n')
            f_init_rslit[[i+1],:] = f_init_rslit[[i+1],:] - fij_rslit
            continue






###############################################################################
#
########################## Init Force  for topbotslitxy     ############
#  
###############################################################################

rijlist_topbot = []
f_init_topbot = np.zeros_like(topbotslitxy)
V_init_topbot = []

for i in range(len(topbotslitxy)):
        rij_topbot = topbotslitxy[[i],:]-topbotslitxy_origpos[[i],:]
        rij_topbot       = rij_topbot - box*np.rint(rij_topbot/box)
        rijlist_topbot.append(rij_topbot)
        pot = .5*kconst*rij_topbot
        V_init_topbot.append(pot)
        fij_topbot = -1*kconst*rij_topbot
        f_init_topbot[[i],:] = fij_topbot
                                          

                                          
Varr_init_topbot = np.concatenate(V_init_topbot,axis=0)
SumV_init_topbot = np.sum([Varr_init_topbot])





###############################################################################
#
#################### Init pos aka verlet for topbotslitxy     #################
#
###############################################################################


rxold_topbot = topbotslitxy[:,0] - v_topbot[:,0]*dt
ryold_topbot = topbotslitxy[:,1] - v_topbot[:,1]*dt
rxnow_topbot = topbotslitxy[:,0]
rynow_topbot = topbotslitxy[:,1]
rxnew_topbot = np.zeros_like(topbotslitxy[:,0])
rynew_topbot = np.zeros_like(topbotslitxy[:,1])
dtsq  = dt**2
rnew_topbot  = np.zeros_like(topbotslitxy[:,:])


for i in range(len(topbotslitxy)):
    rxnew_topbot[i] = 2*rxnow_topbot[i] - rxold_topbot[i] + dtsq*f_init_topbot[i,0]/m_topbot
    rynew_topbot[i] = 2*rynow_topbot[i] - ryold_topbot[i] + dtsq*f_init_topbot[i,0]/m_topbot
    rnew_topbot[i,0] = rxnew_topbot[i]
    rnew_topbot[i,1] = rynew_topbot[i]
    

    

dfrnew_topbot = pd.DataFrame(rnew_topbot)                 #use this to calc 
plt.scatter(dfrnew_topbot[0],dfrnew_topbot[1])             #position change


def New_Temperature_topbot():
    global velocityx_topbot,velocityy_topbot,velocity_topbot,SumVelocity_topbot
    global KineticEnergy2_topbot,NewTemp_topbot
    
    velocityx_topbot  = (rxnew_topbot[0:61] - rxold_topbot[0:61])/(2*dt)
    velocityy_topbot  = (rynew_topbot[0:61] - ryold_topbot[0:61])/(2*dt)
    velocity_topbot   = np.sqrt(velocityx_topbot**2 + velocityy_topbot**2)
    Velocitysq_topbot = velocity_topbot**2
    KineticEnergy2_topbot = .5*m_topbot*(np.sum(Velocitysq_topbot))
    NewTemp_topbot = KineticEnergy2_topbot/((len(topbotslitxy))*kb)
    
New_Temperature_topbot()


###############################################################################
#
#################### Init pos aka verlet for rslit     #################
#
#   !! Only move the first 61 atoms
###############################################################################

rxold_rslit  = rslit[:,0]  - v_rslit[:,0]*dt
ryold_rslit  = rslit[:,1] - v_rslit[:,1]*dt
rxnow_rslit  = rslit[:,0]
rynow_rslit  = rslit[:,1]
rxnew_rslit  = np.zeros_like(rslit[:,0])
rynew_rslit  = np.zeros_like(rslit[:,1])
dtsq   = dt**2
rnew_rslit   = np.zeros_like(rslit[:,:])

for i in range(len(r)):
    # print(i)
    rxnew_rslit[i] = 2*rxnow_rslit[i] - rxold_rslit[i] + dtsq*f_init_rslit[i,0]/m
    rynew_rslit[i] = 2*rynow_rslit[i] - ryold_rslit[i] + dtsq*f_init_rslit[i,0]/m
    rnew_rslit[i,0] = rxnew_rslit[i]
    rnew_rslit[i,1] = rynew_rslit[i]

    if (rxnew_rslit[i] > box2):
        rxnew_rslit[i] = rxnew_rslit[i] - box
    elif (rxnew_rslit[i] < -1*box2):
        rxnew_rslit[i] = rxnew_rslit[i] + box
    else:
        rxnew_rslit[i] = rxnew_rslit[i]
    if (rynew_rslit[i] > box2):
        rynew_rslit[i] = rynew_rslit[i] - box
    elif (rynew_rslit[i] < -1*box2):
        rynew_rslit[i] = rynew_rslit[i] + box
    else:
        rynew_rslit[i] = rynew_rslit[i]
    
    
  
# =============================================================================
# #adds rnew_topbot pos to rnew_rslit at 61 index after scaling
rnew_rslit[61:,:] = rnew_topbot[0:,:]  
rxnew_rslit[61:] = rnew_topbot[0:,0] 
rynew_rslit[61:] = rnew_topbot[0:,1] 
rxnow_rslit[61:] = rxnow_topbot[::] 
rynow_rslit[61:] = rynow_topbot[0:] 
rxold_rslit[61:] = rxold_topbot[0:] 
ryold_rslit[61:] = ryold_topbot[0:] 
# =============================================================================
  


dfrnew_rslit = pd.DataFrame(rnew_rslit)                 #use this to calc 
plt.scatter(dfrnew_rslit[0],dfrnew_rslit[1])            #position change for 




def New_Temperature_rslit():
    global velocityx_rslit,velocityy_rslit,velocity_rslit,SumVelocity_rslit
    global KineticEnergy2_rslit,NewTemp_rslit
    
    velocityx_rslit  = (rxnew_rslit[0:61] - rxold_rslit[0:61])/(2*dt)
    velocityy_rslit  = (rynew_rslit[0:61] - ryold_rslit[0:61])/(2*dt)
    velocity_rslit   = np.sqrt(velocityx_rslit**2 + velocityy_rslit**2)
    Velocitysq_rslit = velocity_rslit**2
    KineticEnergy2_rslit = .5*m*(np.sum(Velocitysq_rslit))
    NewTemp_rslit = KineticEnergy2_rslit/((len(vel))*kb)
    
New_Temperature_rslit()




###############################################################################
#
#################### scale of rslit     ######################################
#
#   
###############################################################################


rxnow1_rslit = rxnow_rslit
rynow1_rslit = rynow_rslit
rxold1_rslit = rxold_rslit
ryold1_rslit = ryold_rslit
rxnew1_rslit= np.zeros_like(rxnow1_rslit)
rynew1_rslit= np.zeros_like(rynow1_rslit) 
   
a = np.sqrt(temp/NewTemp_rslit)
print('this is a ', a)
ab = np.sqrt(temp/NewTemp_topbot)
print('this is ab ', ab)

vx_rslit           = (rxnew_rslit - rxold1_rslit)/(2*dt)
vy_rslit           = (rynew_rslit - ryold1_rslit)/(2*dt)
rxnew1_rslit[:61]       = rxnew_rslit[:61] + vx_rslit[:61]*(a-1)*dt  
rynew1_rslit[:61]       = rynew_rslit[:61] + vy_rslit[:61]*(a-1)*dt
rxnew1_rslit[61:]       = rxnew_rslit[61:] + vx_rslit[61:]*(ab-1)*dt  
rynew1_rslit[61:]       = rynew_rslit[61:] + vy_rslit[61:]*(ab-1)*dt

vx_rslit[:61]           = a*vx_rslit[:61]
vy_rslit[:61]           = a*vy_rslit[:61]
vx_rslit[61:]      = ab*vx_rslit[61:]
vy_rslit[61:]      = ab*vx_rslit[61:]

rxold1_rslit  = rxnow1_rslit
ryold1_rslit  = rynow1_rslit
for i in range(len(rslit)): 
    if i <= 60:

        if (rxnew1_rslit[i] > box2):
            rxnew1_rslit[i] = rxnew1_rslit[i] - box
            rxold1_rslit[i] = rxold1_rslit[i] - box
        elif (rxnew1_rslit[i] < -1*box2):
            rxnew1_rslit[i] = rxnew1_rslit[i] + box
            rxold1_rslit[i] = rxold1_rslit[i] + box
        else:
            rxnew1_rslit[i] = rxnew1_rslit[i]
            rxold1_rslit[i] = rxold1_rslit[i]
        if (rynew1_rslit[i] > box2):
            rynew1_rslit[i] = rynew1_rslit[i] - box
            ryold1_rslit[i] = ryold1_rslit[i] - box
        elif (rynew1_rslit[i] < -1*box2):
            rynew1_rslit[i] = rynew1_rslit[i] + box
            ryold1_rslit[i] = ryold1_rslit[i] + box
        else:
            rynew1_rslit[i] = rynew1_rslit[i]
            ryold1_rslit[i] = ryold1_rslit[i]

    elif i >60:
        print('fucking loop')
    # rxnow1_rslit[i]     = rxnew1_rslit[i]
    # rynow1_rslit[i]     = rynew1_rslit[i]
        
print('This is i in initscale',i)    

print('WE HAVE LEFT THE LOOP')
print("POOOOP")
        
velocitytest_rslit   = np.sqrt(vx_rslit**2 + vy_rslit**2)
Velocitysqtest_rslit = velocitytest_rslit**2

KineticEnergy2test_topbot=(.5*m_topbot*(np.sum(Velocitysqtest_rslit[61:])))
NewTemptest_topbot=KineticEnergy2test_topbot/(len(Velocitysqtest_rslit[61:])*kb)

KineticEnergy2test_rslithex=(.5*m*(np.sum(Velocitysqtest_rslit[0:61])))
NewTemptest_rslithex = KineticEnergy2test_rslithex/(len(vel)*kb)

rxnow1_rslit  = rxnew1_rslit
rynow1_rslit  = rynew1_rslit
rnew3_rslit   = np.vstack((rxnew1_rslit,rynew1_rslit)).T

dfrnew3_rslit = pd.DataFrame(rnew3_rslit)                 #use this to calc 
plt.scatter(dfrnew3_rslit[0],dfrnew3_rslit[1])
plt.title('Init scale')            #position change for 




# =============================================================================
# !!!!!!!!   #set rnew3_rslit[61:,:] to rnew_topbot    !!!!!!!!!!!!!
# !!!!!!!   rnew_topbot=rnew3_rslit[61:,:]            !!!!!!!!!!!!!!!
# =============================================================================



 

dfV=pd.DataFrame()
dfKE=pd.DataFrame()


NewTemp1 = []



###############################################################################
#
#################### Equilibration loop     ###################################
#
###############################################################################


rnewijlist_rslit=[]

z = 0
N = 1000
while z < N:    ##################################################

    
# =============================================================================
#                Calculate force for rslit in EQUIL
# =============================================================================
    
    f_rslit=np.zeros_like(rnew3_rslit)
    V_rslit= []
    
    for i in range(len(r)-1):
        for j in range(i+1,len(rslit)):
            if (i <= 59) and (j <=60):     #argon-argon
                rnewij_rslit = rnew3_rslit[[i],:] - rnew3_rslit[[j],:]
                rnewij_rslit = rnewij_rslit - box*np.rint(rnewij_rslit/box)
                rnewijlist_rslit.append(rnewij_rslit)
                rnewij_sq_rslit    = np.sum(rnewij_rslit**2)
                sr2       = sig**2 / rnewij_sq_rslit # in sigma=1 units
                sr6       = sr2 ** 3
                sr12      = sr6 ** 2
                pot       = (sr12-sr6)
                V_rslit.append(4*eps*pot)
                vir       = pot + sr12 # LJ pair virial
                fij_rslit       = 24*eps* (rnewij_rslit * vir * sr2 / sig**2) # LJ pair forces
                # print(fij)
                f_rslit[[i],:]   = f_rslit[[i],:] + fij_rslit
                # print(f_init[[i],:],"thisis finiti",'\n')
                f_rslit[[i+1],:] = f_rslit[[i+1],:] - fij_rslit
                continue
            
            elif (i <= 59) and (j > 60):           #argon - slitpore   
                
                rnewij_rslit = rnew3_rslit[[i],:] - rnew3_rslit[[j],:]
                rnewij_rslit = rnewij_rslit - box*np.rint(rnewij_rslit/box)
                rnewijlist_rslit.append(rnewij_rslit)
                rnewij_sq_rslit    = np.sum(rnewij_rslit**2)
                sr2       = sig**2 / rnewij_sq_rslit # in sigma=1 units
                sr6       = sr2 ** 3
                sr12      = sr6 ** 2
                pot       = (sr12-sr6)
                V_rslit.append(4*eps*pot)
                vir       = pot + sr12 # LJ pair virial
                fij_rslit       = 24*eps12* (rnewij_rslit * vir * sr2 / sig**2) # LJ pair forces
                # print(fij)
                f_rslit[[i],:]   = f_rslit[[i],:] + fij_rslit
                # print(f_init[[i],:],"thisis finiti",'\n')
                f_rslit[[i+1],:] = f_rslit[[i+1],:] - fij_rslit
                continue
    # Varr_rslit = np.concatenate(V_rslit,axis=0)
    # SumV_rslit = np.sum([Varr_rslit])
    # dfSumV_rslit=pd.DataFrame([{'PE':SumV_rslit}])    !!!!
    # dfV=dfV.append(dfSumV_rslit,ignore_index=True)    !!!!
    
    


# =============================================================================
# # calculate force for topbotslit but use rslit in EQUIL
# =============================================================================

    V_topbot = []

    for i in range(len(topbotslitxy)):
            rnewij_topbot = rnew3_rslit[[i+61],:]-topbotslitxy_origpos[[i],:]
            rnewij_topbot       = rnewij_topbot - box*np.rint(rnewij_topbot/box)
            rijlist_topbot.append(rnewij_topbot)
            pot = .5*kconst*rnewij_topbot
            V_topbot.append(pot)
            fij_topbot = -1*kconst*rnewij_topbot
            f_rslit[[i+61],:] =  fij_topbot

# # =============================================================================
# #               #calculate pos for combined rslit EQUIL
# # =============================================================================
     
    dtsq=dt**2
    
    
    
    rxnew2_rslit = np.zeros_like(rxnew1_rslit)
    rynew2_rslit = np.zeros_like(rxnew1_rslit)
    rxold2_rslit = np.zeros_like(rxnew1_rslit)
    ryold2_rslit = np.zeros_like(rxnew1_rslit)
    rxnow2_rslit = np.zeros_like(rxnew1_rslit)
    rynow2_rslit = np.zeros_like(rxnew1_rslit)
    # vx_rslit     = np.zeros_like(rxnew1_rslit)       
    # vy_rslit     = np.zeros_like(rxnew1_rslit)

    for i in range(len(rslit)): #fix m for two parts of rlist by making if statement
        if i <= 60:   
            # print("i is below 60",i)
            rxnew2_rslit[i] = 2*rxnow1_rslit[i] - rxold1_rslit[i] + dtsq*(f_rslit[i,0]/m)
            rynew2_rslit[i] = 2*rynew1_rslit[i] - ryold1_rslit[i] + dtsq*(f_rslit[i,1]/m)
            vx_rslit[i]     = (rxnew2_rslit[i] - rxold1_rslit[i]) /(2*dt)
            vy_rslit[i]     = (rynew2_rslit[i] - ryold1_rslit[i]) /(2*dt)
            rxold1_rslit[i]       = rxnow1_rslit[i]
            ryold1_rslit[i]       = rynow1_rslit[i]
            if (rxnew2_rslit[i] > box2):
                # print('first if')
                rxnew2_rslit[i] = rxnew2_rslit[i] - box
                rxold1_rslit[i] = rxold1_rslit[i] - box
            elif (rxnew2_rslit[i] < -1*box2):
                # print('first elif')
                rxnew2_rslit[i] = rxnew2_rslit[i] + box
                rxold1_rslit[i] = rxold1_rslit[i] + box
            else:
                # print('first else')
                rxnew2_rslit[i] = rxnew2_rslit[i]
                rxold1_rslit[i] = rxold1_rslit[i]
            if (rynew2_rslit[i] > box2):
                # print('second if ')
                rynew2_rslit[i] = rynew2_rslit[i] - box
                ryold1_rslit[i] = ryold1_rslit[i] - box
            elif (rynew2_rslit[i] < -1*box2):
                # print('second elif')
                rynew2_rslit[i] = rynew2_rslit[i] + box
                ryold1_rslit[i] = ryold1_rslit[i] + box
            else:
                # print('second else')
                rynew2_rslit[i] = rynew2_rslit[i]
                ryold1_rslit[i] = ryold1_rslit[i]
            rxnow1_rslit[i]     = rxnew2_rslit[i] #!changed and added at end due to scale
            rynow1_rslit[i]     = rynew2_rslit[i]
            
        elif i > 60:
            # print("i has passed this 60",i)
            rxnew2_rslit[i] = 2*rxnow1_rslit[i] - rxold1_rslit[i] + dtsq*f_rslit[i,0]/m_topbot
            rynew2_rslit[i] = 2*rynew1_rslit[i] - rxold1_rslit[i] + dtsq*f_rslit[i,1]/m_topbot
            vx_rslit[i]     = (rxnew2_rslit[i] - rxold1_rslit[i]) /(2*dt)
            vy_rslit[i]     = (rynew2_rslit[i] - ryold1_rslit[i]) /(2*dt)
            
            rxold1_rslit[i]       = rxnow1_rslit[i]
            ryold1_rslit[i]       = rynow1_rslit[i]
            # rxnow1_rslit[i]     = rxnew2_rslit[i]
            # rynow1_rslit[i]     = rynew2_rslit[i]
            
            
            # if (rxnew2_rslit[i] > box2):
            #     print('fuckit')
            #     rxnew2_rslit[i] = rxnew2_rslit[i] - box
            #     rxold1_rslit[i] = rxold1_rslit[i] - box
            # elif (rxnew2_rslit[i] < -1*box2):
            #     rxnew2_rslit[i] = rxnew2_rslit[i] + box
            #     rxold1_rslit[i] = rxold1_rslit[i] + box
            # else:
            #     rxnew2_rslit[i] = rxnew2_rslit[i]
            #     rxold1_rslit[i] = rxold1_rslit[i]
            # if (rynew2_rslit[i] > box2):
            #     rynew2_rslit[i] = rynew2_rslit[i] - box
            #     ryold1_rslit[i] = ryold1_rslit[i] - box
            # elif (rynew2_rslit[i] < -1*box2):
            #     rynew2_rslit[i] = rynew2_rslit[i] + box
            #     ryold1_rslit[i] = ryold1_rslit[i] + box
            # else:
            #     rynew2_rslit[i] = rynew2_rslit[i]
            #     ryold1_rslit[i] = ryold1_rslit[i]  
            # rxnow1_rslit[i]     = rxnew2_rslit[i] #! changed and added at end due to scale
            # rynow1_rslit[i]     = rynew2_rslit[i]
            
            
    rxnow1_rslit  = rxnew1_rslit
    rynow1_rslit  = rynew1_rslit      
    rnew3_rslit=np.vstack((rxnow1_rslit,rynow1_rslit)).T
    # plt.scatter(rnew3_rslit[:,0],rnew3_rslit[:,1])
    # print(np.shape(rnew3_rslit))
    
    # New Temperature for scaling    
    velocity1_rslit   = np.sqrt(vx_rslit**2 + vy_rslit**2)
    Velocitysq1_rslit = velocity1_rslit**2
    
    KineticEnergy21_rslithex = .5*m*(np.sum(Velocitysq1_rslit[0:61]))
    NewTemp1_rslithex = KineticEnergy21_rslithex/((len(r)*kb))
  
    KineticEnergy21_topbot = .5*m_topbot*(np.sum(Velocitysq1_rslit[61:]))
    NewTemp1_topbot = KineticEnergy21_rslithex/((len(topbotslitxy)*kb))
    
    
    carr = np.asarray([['b'],['r']])
    carr2 = np.repeat(carr,[1,len(rslit)-1],axis=0)
    carrdf=pd.DataFrame(carr2)
    
    
    # =============================================================================
    #     # Determine if Scaling
    # =============================================================================
        
    if z % 10 == 0:
        # dfKineticEnergy2test2=pd.DataFrame([{'KE':KineticEnergy21}])
        # dfKE=dfKE.append(dfKineticEnergy2test2,ignore_index=True)
        dfrnew3_rslit = pd.DataFrame(rnew3_rslit)
        fig1 = plt.figure()
        plt.scatter(dfrnew3_rslit[0]/(1e-9),dfrnew3_rslit[1]/(1e-9),c=carrdf[0])
        plt.xlabel('Distance (nm)', fontname='arial', fontsize=14)
        plt.ylabel('Distance (nm)', fontname='arial', fontsize=14)
        plt.xticks([-5,-4,-3,-2,-1,0,1,2,3,4,5], fontname='arial', fontsize=12)
        plt.yticks([-5,-4,-3,-2,-1,0,1,2,3,4,5], fontname='arial', fontsize=12)
        plt.xlim(-5,5)
        plt.ylim(-5,5)
        plt.title('Equil')
        # fig1.savefig('61 Particles @ 55 K.jpg', bbox_inches='tight')
        plt.show()
        z=z+1
    
    elif z % 20 == 0:
        

            
        a = np.sqrt(temp/NewTemp_rslit)   #!!! fix newtemp_rslit to avg
        
        ab = np.sqrt(temp/NewTemp_topbot) #!!!
        print('this is a ', a)
        print('this is ab ', ab)
        rxnew1_rslit = np.zeros_like(rxnow1_rslit)
        rynew1_rslit = np.zeros_liek(rynow1_rslit)
        
         #places 1's here
        vx_rslit           = (rxnew1_rslit - rxold1_rslit)/(2*dt)
        vy_rslit           = (rynew1_rslit - ryold1_rslit)/(2*dt)
        rxnew1_rslit[:61]       = rxnew1_rslit[:61] + vx_rslit[:61]*(a-1)*dt  
        rynew1_rslit[:61]       = rynew1_rslit[:61] + vy_rslit[:61]*(a-1)*dt
        rxnew1_rslit[61:]       = rxnew1_rslit[61:] + vx_rslit[61:]*(ab-1)*dt
        rynew1_rslit[61:]       = rynew1_rslit[61:] + vy_rslit[61:]*(ab-1)*dt
        
        vx_rslit[:61]           = a*vx_rslit[:61]
        vy_rslit[:61]           = a*vy_rslit[:61]
        vx_rslit[61:]           = ab*vx_rslit[61:]
        vy_rslit[61:]           = ab*vy_rslit[61:]
        
        rxold1_rslit  = rxnow1_rslit
        ryold1_rslit  = rynow1_rslit
        for i in range(len(rslit)):
            if (rxnew1_rslit[i] > box2):
                rxnew1_rslit[i] = rxnew1_rslit[i] - box
                rxold1_rslit[i] = rxold1_rslit[i] - box
            elif (rxnew1_rslit[i] < -1*box2):
                rxnew1_rslit[i] = rxnew1_rslit[i] + box
                rxold1_rslit[i] = rxold1_rslit[i] + box
            else:
                rxnew1_rslit[i] = rxnew1_rslit[i]
                rxold1_rslit[i] = rxold1_rslit[i]
            if (rynew1_rslit[i] > box2):
                rynew1_rslit[i] = rynew1_rslit[i] - box
                ryold1_rslit[i] = ryold1_rslit[i] - box
            elif (rynew1_rslit[i] < -1*box2):
                rynew1_rslit[i] = rynew1_rslit[i] + box
                ryold1_rslit[i] = ryold1_rslit[i] + box
            else:
                rynew1_rslit[i] = rynew1_rslit[i]
                ryold1_rslit[i] = ryold1_rslit[i]
            
                
        velocitytest_rslit   = np.sqrt(vx_rslit**2 + vy_rslit**2)
        Velocitysqtest_rslit = velocitytest_rslit**2
        
        KineticEnergy2test_equil_topbot=(.5*m_topbot*(np.sum(Velocitysqtest_rslit[61:])))
        NewTemptest_equil_topbot=KineticEnergy2test_equil_topbot/(len(Velocitysqtest_rslit[61:])*kb)
        
        KineticEnergy2test_equil_rslithex=(.5*m*(np.sum(Velocitysqtest_rslit[0:61])))
        NewTemptestequil_equil_rslithex = KineticEnergy2test_equil_rslithex/(len(vel)*kb)
        
        rxnow1_rslit  = rxnew1_rslit
        rynow1_rslit  = rynew1_rslit
        rnew3_rslit   = np.vstack((rxnew1_rslit,rynew1_rslit)).T
        z=z+1
    else:
        # dfKineticEnergy2test2=pd.DataFrame([{'KE':KineticEnergy21}])
        # dfKE=dfKE.append(dfKineticEnergy2test2,ignore_index=True)
    
        z=z+1    
    

    
    
    
  


