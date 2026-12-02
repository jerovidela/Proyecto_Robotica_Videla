d1 = 0.55;
a1 = 0.73;
a2 = 1.35;
a3 = 0.115;
d4 = 1.82;
d6 = 0.215;
railLen = 8.4;    % recorrido del riel: KL 4000 de 0.4 a 30.4 m en pasos de 0.5 m
h_riel = 0.689;   % superficie de montaje del carro sobre el piso: 125 + 564 mm (Spez KL 4000, fig. 4-3)
z_cama = h_riel + 0.3;   % altura de la cama de impresion, 0.3 m sobre la base
qlim = deg2rad([-185  185;
                 -120   70;
                 -120  168;
                 -350  350;
                 -125  125;
                 -350  350]);

dh = [ 0   0    0     pi/2     1 ;
       0   d1   a1   -pi/2  0 ;
       0   0    a2    0     0 ;
       0   0    a3   -pi/2  0 ;
       0   d4   0     pi/2  0 ;
       0   0    0    -pi/2  0 ;
       0   d6   0     0     0 ];

R = SerialLink(dh, 'name', 'KR120 R3900');

% Offset de A3: asi q(4) es el A3 de la hoja de datos (theta3 = A3 - 90)
R.links(4).offset = -pi/2;

% Herramienta: el TCP es la boquilla del extrusor, tx sobre el x de la brida y tz hacia afuera
% de la brida sobre su z, que sigue el eje de A6
tx = 0.75;
ty = 0;
tz = 0.3;
ang = pi/2;
R.tool = SE3(tx,ty,tz) * SE3.Ry(ang);

% Base sobre el carro del riel, girada para que el riel corra segun +Y
R.base = SE3(0, 0, h_riel) * SE3.Rx(-pi/2);

% Limites con el riel primero, eslabon por eslabon para respetar unidades
qlim7 = [0 railLen; qlim];
for i = 1:7
    R.links(i).qlim = qlim7(i,:);
end

% Tolerancia numerica para comparar resultados y evaluar errores
tol = sqrt(eps);

% Opciones para dibujar el robot con plot (scale achica las articulaciones, que el toolbox
% dimensiona con el alcance y el riel lo agranda mucho)
opciones_plot = {'noname', 'notiles', 'noshadow', 'nowrist', 'scale', 0.2, 'delay', 0, 'view', [50 25]};

% Copia del robot solo para dibujar: plot arma la herramienta desde la boquilla, primero sobre el
% x y despues sobre el z de su marco. Sin el giro Ry el x queda sobre el eje del extrusor y el
% dibujo sale como el extrusor montado; la boquilla y la muñeca quedan en el mismo punto
R_dibujo = SerialLink(R);
R_dibujo.tool = SE3(tx, ty, tz);

% Todas las figuras se abren como pestañas de una misma ventana
set(groot, 'DefaultFigureWindowStyle', 'docked');
