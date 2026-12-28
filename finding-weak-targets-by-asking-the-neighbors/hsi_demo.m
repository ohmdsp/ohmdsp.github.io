% Filename: hsi_demo.m
% Author: ohmdsp
%
% Finds weak targets in a hyperspectral scene, first one pixel at a time
% with the ACE detector, and then by asking if the neighbors agree.
% Works in MATLAB and GNU Octave.
%
% Needs two files from the MUUFL Gulfport data set, in this folder
% or in a folder named data:
%   muufl_gulfport_campus_w_lidar_1.mat and tgt_img_spectra.mat
%   https://github.com/GatorSense/MUUFLGulfport
%==============================================================
clear all; close all
if exist('data', 'dir'), addpath('data'); end
load muufl_gulfport_campus_w_lidar_1.mat
load tgt_img_spectra.mat
X = double(hsi.Data);                   % Rows x columns x bands
[nr, nc, nb] = size(X);
t = double(tgt_img_spectra.spectra(:,4));   % Pea green cloth
ok = hsi.valid_mask > 0;

%%%%% Leave out the real panels that have the same color %%%%%
g = hsi.groundTruth;
for k = 1:length(g.Targets_Type)
  if strcmp(g.Targets_Type{k}, 'pea green')
    r = double(g.Targets_rowIndices(k));  c = double(g.Targets_colIndices(k));
    ok(max(r-3,1):min(r+3,nr), max(c-3,1):min(c+3,nc)) = false;
  end
end

%%%%% Mix 15 weak targets into the scene, 3 x 3 pixels each %%%%%
frac = 0.15;                            % Share of each pixel
if exist('seed_targets','var') == 0, rand('seed', 7); end
truth = false(nr, nc);  count = 0;
while count < 15
  r = ceil(rand*(nr-12)) + 5;  c = ceil(rand*(nc-12)) + 5;
  near = truth(r-4:r+6, c-4:c+6);  good = ok(r-2:r+4, c-2:c+4);
  if all(good(:)) && ~any(near(:))
    truth(r:r+2, c:c+2) = true;  count = count + 1;
  end
end
Y = reshape(X, nr*nc, nb);
Y(truth(:),:) = (1-frac)*Y(truth(:),:) + frac*repmat(t.', sum(truth(:)), 1);

%%%%% ACE: the angle to the target after whitening %%%%%
mu = mean(Y(ok(:),:), 1);
W  = inv(chol(cov(Y(ok(:),:)), 'lower'));
Z  = (Y - repmat(mu, nr*nc, 1))*W.';
s  = W*(t - mu.');
co = (Z*s)./(sqrt(sum(Z.^2, 2))*norm(s));     % Cosine of the angle
A  = reshape(sign(co).*co.^2, nr, nc);
A(hsi.valid_mask == 0) = 0;

%%%%% Score to probability %%%%%
a = min(max(A, 0), 0.9999);
p = (1 - exp(-14.2*a./(1 - a))).^2.1;

%%%%% Do at least 3 neighbors in a row agree? %%%%%
dr = [-1 -1 -1 0 1 1 1 0];              % Around the ring, in order
dc = [-1 0 1 1 1 0 -1 -1];
P = zeros(nr+2, nc+2);  P(2:end-1, 2:end-1) = p;
q = zeros(nr, nc, 8);
for k = 1:8
  q(:,:,k) = P((2:nr+1) + dr(k), (2:nc+1) + dc(k));
end
agree = prod(q, 3);                     % All 8 neighbors
for n = 3:7                             % A run of exactly n
  for k = 1:8                           % Starting at neighbor k
    in  = mod(k-1 + (0:n-1), 8) + 1;
    out = mod(k-1 + (n:7),   8) + 1;
    agree = agree + prod(q(:,:,in), 3).*prod(1 - q(:,:,out), 3);
  end
end
N = p.*agree;

%%%%% Score: false alarms against targets found %%%%%
name = {'ACE alone', 'With neighbors'};  map = {A, N};
figure(1); hold on
for k = 1:2
  v = map{k}(ok);  y = truth(ok);
  [v, order] = sort(v, 'descend');  y = y(order);
  fa{k} = cumsum(~y);  pd{k} = cumsum(y)/sum(y);
  fprintf('%-15s finds %.0f%% of target pixels at 10 false alarms\n', ...
    name{k}, 100*max(pd{k}(fa{k} <= 10)));
  plot(max(fa{k}, 0.5), 100*pd{k});
end
set(gca, 'XScale', 'log'); xlim([0.5 1e4]); grid on; legend(name{:});
xlabel('False alarm pixels'); ylabel('Target pixels found (%)');
figure(2)
subplot(1,3,1); image(min(max(double(hsi.RGB),0),1)); axis image; title('Scene');
subplot(1,3,2); imagesc(A, [0 0.4]); axis image; title(name{1});
subplot(1,3,3); imagesc(N, [0 0.5]); axis image; title(name{2});
