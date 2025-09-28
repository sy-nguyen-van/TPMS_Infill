clc; clear all; close all
folder = 'CSV_Files';
% ====START======
TPMS = 'Gyroid'; %  'Primitive'    'IWP'         'Gyroid'
number_X = 500; % Number of point along x,y,z axis
number_Y = 200; % Number of point along x,y,z axis
number_Z = 200; % Number of point along x,y,z axis
min_thick = 5e-2; % Minimum thickness
tol_thickness = 5e-2; % Tolerance of thickness for void region, just add cause we will force these region has 0 thickness
% ==READ DATA FROM TOPOLOGY OPTIMIZATION====
Size = 5.0;
Name_File = append(folder,'/',TPMS,'_Size_',num2str(Size),'.csv');
Data_O = table2array(readtable(Name_File)); % Convert from table to matrix in Matlab
% ===MESH INFORMATION====
Data_L = Data_O;
Data_L(:,1)= -1*Data_L(:,1);
Data_O = [Data_O;Data_L];
% ===MESH INFORMATION====
L = abs(Data_O(1,2)- Data_O(2,2)); % Cell size
Dimension = max(Data_O(:,1)) + 0.5*L;
No_ele =  size(Data_O,1);
No_cell = Dimension/L;
% ===================================
Data = Data_O;
index = find(Data(:,4)< min_thick); % Find row in which its thickness < min_thickness
Data(index,4) =  Data(index,4) + tol_thickness; % Add a tol of thickness before interpolation
% X,Y and thickness
x1 = Data(:,1);  % X
y1 = Data(:,2);  % Y
z1 = Data(:,3);  % Z
v1 = Data(:,4);  % Thickness
% ================
Thick_interpolation = scatteredInterpolant(x1,y1,z1,v1);
% ======EXPORTING TO STL FILES=============
x_min_i = min(Data_O(:,1)) - 0.5*L; % xmin of the current lattice
x_max_i = max(Data_O(:,1)) + 0.5*L; % xmax of the current lattice
y_min_i = min(Data_O(:,2)) - 0.5*L; % ymin of the current lattice
y_max_i = max(Data_O(:,2)) + 0.5*L; % ymin of the current lattice
z_min_i = min(Data_O(:,3)) - 0.5*L; % ymin of the current lattice
z_max_i = max(Data_O(:,3)) + 0.5*L; % ymin of the current lattice
%----------------------
XX = linspace(x_min_i,x_max_i,number_X);
YY = linspace(y_min_i,y_max_i,number_Y);
ZZ = linspace(z_min_i,z_max_i,number_Z);
%=======================
% meshgrid for X,Y,Z
[X,Y,Z]= meshgrid(XX,YY,ZZ);
% Create TPMS function using grid domains x,y,z
v = sin(2*pi*X/L).*cos(2*pi*Y/L) + sin(2*pi*Z/L).*cos(2*pi*X/L) + sin(2*pi*Y/L).*cos(2*pi*Z/L);
%--------------------------------------------------------------------------
[Xq,Yq,Zq] = meshgrid(XX,YY,ZZ); % % meshgrid for X,Y to predict thickness
Xq = reshape(Xq,[number_X*number_Y*number_Z,1]);
Yq = reshape(Yq,[number_X*number_Y*number_Z,1]);
Zq = reshape(Zq,[number_X*number_Y*number_Z,1]);
thick =  Thick_interpolation(Xq,Yq,Zq); % Thickness of each point in space
thick = reshape(thick,[number_Y,number_X,number_Z]);
Cq = thick./0.198; % Transform from thickness to iso-values
% Filter of lattices in which its thickness < minimum thick
% ====EQUATIONS=====
ff =(v + Cq).*(v - Cq); % sheet-network
[f1, v1]= isosurface(X,Y,Z,ff,0);
[f2, v2]= isocaps(X,Y,Z,ff,0, "below");
f3 = [f1; f2+length(v1(:,1))];
v3 = [v1; v2];
%====STORE DATA FOR STL FILES===
F = f3;
V = v3 ;
% Export to .stl files
stlwrite(strcat(folder,'/',TPMS,'_Size_',num2str(Size),'.stl'),F,V);

