% Solves the 1D Poisson's equation with Robin boundary conditions
% same example as elliptic1D that uses addScalarBC1D
%

clc
close all

addpath('../../src/matlab_octave')

west = 0;  % Domain's limits
east = 1;

k = 4;  % Operator's order of accuracy
m = 10;  % Minimum number of cells to attain the desired accuracy
dx = (east-west)/m;  % Step length
grid = [west west+dx/2 : dx : east-dx/2 east]; % grid

% Robin boundary conditions
dc = [0;1];
nc = [1;0];
v = [0;2];

L = lap(k, m, dx);  % 1D Mimetic laplacian operator
U = ones(size(grid))'; % RHS (force function)
[L0,U0] = addScalarBC1D(L,U,k,m,dx,dc,nc,v); % add BC to system
U0 = L0\U0;  % Solve a linear system of equations
u_exact = 0.5 * grid.^2 + 2 * grid - 1.5;

% Plot result
plot(grid, U0, 'o')
hold on
plot(grid, u_exact)
legend('Approximated', 'Analytical', 'Location', 'NorthWest')
title('Poisson''s equation with Robin BC where f(x) = 1')
xlabel('x')
ylabel('u(x)')
