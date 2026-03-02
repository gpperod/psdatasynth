%GENBIGDATASET Large synthetic dataset generator. By setting the parameters
%   one can obtain datasets which model different configurations.

%   E. Crabu & G. Rodriguez
%   Email: elisa.crabu@unica.it, rodriguez@unica.it
%
%   Last revised April, 2025

% Initialization of the parameters
fsiz = 12;		% font size for figures
displayfactor = 1;	% for displaying images on screen
maxcolor = 1; 		% set the max intensity of colors in graphs
nrow = 4; ncol = 5;	% size of grid for figure

A = 2;			% horizontal size of image in units of length
albedotype = 1;		% test albedo index
r = 101;		% horizontal size of image in pixels
s = 101;		% vertical size of image in pixels

% Choose the configuration of the problem.
nl = 100;		% number of light sources
funlist = [1:5];	% indices of test functions
reflist = [0 1e-1];	% list of reflection tolerances (0-no reflection)
dslist = [0 0.1];	% list of noise levels

% Construct light sources
angles = sort(rand(1,nl)*2*pi);	% random angles for light sources
z = 2*rand(1,nl)+.5;		% random z coordinates for light sources

% Create the albedo
D = makealbedo(albedotype,r,s);

% Initialize an empty dataset
M = [];

for funind = funlist	% for each test function

% Construct test surface
surface = struct;
[f,fx,fy,delta] = choosefun(funind);
surface.f = f;
surface.fx = fx;
surface.fy = fy;

for reflectau = reflist	% for each reflection tolerance

if reflectau, reflectau = [reflectau,5]; end	% add reflection factor

for ds = dslist		% for each noise level

noise = ds*randn(1,nl);

% Images with light sources at infinity
L = createlights(angles+noise,z+noise);
[M1,X1,Y1,Z1,N1,h1,B1] = makepsimages(surface,L,A,r,s,D,reflectau);

% Images with light sources at a finite distance (homogeneous coordinates)
Lh = [L;0.5*rand(1,nl)+0.5];
[M2,X2,Y2,Z2,N2,h2,B2] = makepsimages(surface,Lh,A,r,s,D,reflectau);

% Add images to the data matrix
M = [M,M1,M2];

end	% for ds
end	% for reflectau
end	% for funind

% Display a subset of images
npic = size(M,2)/5*4;
nim = nrow*ncol;
stp = floor(npic/nim);
plist = [1:stp:npic]; plist = plist(1:nim);
figure(1)
imlist = {};
for i = 1:nim
	imlist{i} = reshape(squeeze(M(:,plist(i),:)),s,r);
end
montage(imlist,"Size",[4 5],"BorderSize",[2 2])

% Plot light directions
figure(2)
plotlights3d(L,2,fsiz)
title('Light directions','fontsize',fsiz-2)

fprintf('\nA dataset of %d images has been stored in matrix M',size(M,2))
fprintf('\nFigure 1 displays a subset of the pictures')
fprintf('\nFigure 2 show directions of light sources\n')

