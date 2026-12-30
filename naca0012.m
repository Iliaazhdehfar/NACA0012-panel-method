clc; clear; close all

% -----------------------
% NACA 0012 airfoil parameters
% -----------------------
t = 0.12;           % thickness ratio 12%
N = 120;            % number of panels
U_inf = 1.0;        % free-stream velocity
alpha_deg = 0;      % angle of attack
alpha = deg2rad(alpha_deg);

% -----------------------
% Symmetric airfoil coordinates
% -----------------------
beta = linspace(0, pi, N/2 + 1);
x = 0.5 * (1 - cos(beta));   % cosine spacing

% Thickness distribution for NACA 00XX
yt = 5 * t * (0.2969*sqrt(x) - 0.1260*x - 0.3516*x.^2 + ...
              0.2843*x.^3 - 0.1036*x.^4);

% Upper and lower surfaces
xu = x(end:-1:1); yu = yt(end:-1:1);
xl = x(2:end);    yl = -yt(2:end);

% Combine upper and lower points (counterclockwise)
X = [xu, xl];
Y = [yu, yl];
X(end+1) = X(1);
Y(end+1) = Y(1);

% -----------------------
% Build the panels
% -----------------------
dx = diff(X); dy = diff(Y);
S = hypot(dx, dy);
phi = atan2(dy, dx);
xm = 0.5 * (X(1:end-1) + X(2:end));
ym = 0.5 * (Y(1:end-1) + Y(2:end));
N = numel(S);       % actual panel count (includes trailing-edge panel)
tx = cos(phi); ty = sin(phi);
nx = sin(phi); ny = -cos(phi);

% -----------------------
% Influence matrix A and velocity field
% -----------------------
A = zeros(N); VX = zeros(N); VY = zeros(N);

for i = 1:N
    px = xm(i); py = ym(i);
    for j = 1:N
        xj = X(j); yj = Y(j);
        phi_j = phi(j); Sj = S(j);

        dxj = px - xj;
        dyj = py - yj;
        xL =  dxj*cos(phi_j) + dyj*sin(phi_j);
        yL = -dxj*sin(phi_j) + dyj*cos(phi_j);

        r1 = hypot(xL, yL);
        r2 = hypot(xL - Sj, yL);
        th1 = atan2(yL, xL);
        th2 = atan2(yL, xL - Sj);

        uL = (1/(2*pi)) * log(r1 / max(r2, 1e-30));
        vL = (1/(2*pi)) * (th2 - th1);

        ux = uL*cos(phi_j) - vL*sin(phi_j);
        uy = uL*sin(phi_j) + vL*cos(phi_j);

        VX(i,j) = ux; VY(i,j) = uy;
        A(i,j) = ux*nx(i) + uy*ny(i);
    end
    A(i,i) = 0.5;
end

% -----------------------
% Solve source strengths and pressure coefficient
% -----------------------
Ux = U_inf * cos(alpha);
Uy = U_inf * sin(alpha);
b = -(Ux*nx + Uy*ny)';
sigma = A \ b;

Vx_ind = VX * sigma;
Vy_ind = VY * sigma;

Vt = (Ux*tx + Uy*ty)' + (Vx_ind.*tx + Vy_ind.*ty)';
Cp = 1 - (Vt / U_inf).^2;

% -----------------------
% Plot results
% -----------------------
figure
plot(X, Y, '-k'); axis equal; grid on
title('NACA 0012 Geometry')
xlabel('x/c'); ylabel('y/c')

figure
plot(xm, sigma, '-o'); grid on
title('Source Strength \sigma')
xlabel('x/c'); ylabel('\sigma (m^2/s)')

figure
plot(xm, Cp, '-o'); grid on
set(gca, 'YDir','reverse')
title(['Pressure Coefficient C_p  |  \alpha = ', num2str(alpha_deg), '°'])
xlabel('x/c'); ylabel('C_p')
