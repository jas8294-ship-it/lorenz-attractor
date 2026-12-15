
def lorenz(u, sigma, rho, beta):
    x, y, z = u
    return vector(RDF, [
        sigma*(y-x),
        x*(rho-z)-y,
        x*y-beta*z
    ])

# Fourth-order Runge-Kutta method
def rk4(u, h, sigma, rho, beta):
    k1 = lorenz(u, sigma, rho, beta)
    k2 = lorenz(u+h*k1/2, sigma, rho, beta)
    k3 = lorenz(u+h*k2/2, sigma, rho, beta)
    k4 = lorenz(u+h*k3, sigma, rho, beta)

    return u+h*(k1+2*k2+2*k3+k4)/6

@interact
def explore(
    sigma=slider(1,30,0.5,default=10),
    rho=slider(0,100,0.5,default=28),
    beta=input_box(default=8/3,type=RDF),

    x0=slider(-20,20,0.1,default=1),
    y0=slider(-20,20,0.1,default=1),
    z0=slider(0,50,0.1,default=1),

    T=slider(5,100,5,default=50),
    h=input_box(default=0.01,type=RDF),
    compare=checkbox(default=False),
    epsilon=input_box(default=0.0001,type=RDF)
):
    def trajectory(initial):
        u = vector(RDF, initial)
        points = [tuple(u)]

        for n in range(int(T/h)):
            u = rk4(u,h,sigma,rho,beta)
            points.append(tuple(u))

        return points

    P = trajectory((x0,y0,z0))

    G = line3d(P,color='blue',thickness=1)

    # Initial position
    G += point3d((x0,y0,z0),
                 color='red',size=40)

    # Nearby trajectory
    if compare:
        Q = trajectory((x0+epsilon,y0,z0))
        G += line3d(Q,color='orange',thickness=1)

    # Equilibrium points
    G += point3d((0,0,0),color='black',size=30)

    if rho > 1 and beta > 0:
        a = sqrt(beta*(rho-1))
        G += point3d((a,a,rho-1),
                     color='green',size=30)
        G += point3d((-a,-a,rho-1),
                     color='green',size=30)

    show(G,viewer='threejs',
         frame=True,axes=True,
         aspect_ratio=[1,1,1])
