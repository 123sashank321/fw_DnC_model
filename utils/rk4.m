function xn = rk4(x, u, P, dt)
%RK4 One fourth-order Runge-Kutta step of f_lon with u held constant.
k1 = f_lon(x,           u, P);
k2 = f_lon(x + dt/2*k1, u, P);
k3 = f_lon(x + dt/2*k2, u, P);
k4 = f_lon(x + dt*k3,   u, P);
xn = x + dt/6*(k1 + 2*k2 + 2*k3 + k4);
end
