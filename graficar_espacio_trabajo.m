clear; clc; close all;
run('modelo_robot.m');
q_riel = 0;
q1 = 0;                          % A1 = 0: brazo en el plano X-Z

q2 = linspace(qlim(2,1), qlim(2,2), 200);
q3 = linspace(qlim(3,1), qlim(3,2), 200);

X = [];
Z = [];
for i = 1:length(q2)
    for j = 1:length(q3)
        q = [q_riel q1 q2(i) q3(j) 0 0 0];
        T = R.base * R.A(1:6,q);         % centro de muñeca
        X(end+1) = T.t(1);
        Z(end+1) = T.t(3);
    end
end

% Alcance de la boquilla vertical sobre la cama: puntos cada 10 cm en X con el carro
% frente a la boquilla (misma Y), resueltos con la cinematica inversa completa
n = [0; 0; 1];
y0 = 4;
x_ok = [];
for x = 0.2:0.1:4.4
    [q, ~, info] = cinematica_inversa_impresion(R, [x; y0; z_cama], n, y0);
    if info.ok
        x_ok(end+1) = x;
        fprintf('x = %.1f m: A3 = %6.1f, A5 = %6.1f grados, w = %.2f\n', x, rad2deg(q(4)), rad2deg(q(6)), info.w);
    end
end
fprintf('Boquilla vertical sobre la cama: llega de x = %.1f a %.1f m\n', min(x_ok), max(x_ok));

figure('Name', 'Espacio de trabajo')
plot(X, Z, '.', 'MarkerSize', 3)
hold on
plot(x_ok, z_cama*ones(size(x_ok)), 'o', 'MarkerSize', 4, 'LineWidth', 1.2)
plot(0, h_riel, '+', 'MarkerSize', 10, 'LineWidth', 1.5)     % base del robot sobre el carro
text(0.15, h_riel - 0.25, 'base')
axis equal
grid on
xlabel('X [m]')
ylabel('Z [m]')
legend('centro de muñeca', 'boquilla vertical sobre la cama', 'Location', 'southwest')
title('Espacio de trabajo del centro de muñeca (A1 = 0)')
