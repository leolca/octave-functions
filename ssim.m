## Copyright (C) 2026 Leonardo Araujo <leolca@gmail.com>
##
## This program is free software: you can redistribute it and/or modify
## it under the terms of the GNU General Public License as published by
## the Free Software Foundation, either version 3 of the License, or
## (at your option) any later version.
##
## This program is distributed in the hope that it will be useful,
## but WITHOUT ANY WARRANTY; without even the implied warranty of
## MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
## GNU General Public License for more details.
##
## You should have received a copy of the GNU General Public License
## along with this program.  If not, see <https://www.gnu.org/licenses/>.

## -*- texinfo -*-
## @deftypefn  {Function File} {@var{ssimval} =} ssim (@var{A}, @var{ref})
## @deftypefnx {Function File} {[@var{ssimval}, @var{ssimmap}] =} ssim (@var{A}, @var{ref})
## @deftypefnx {Function File} {[@dots{}] =} ssim (@var{A}, @var{ref}, @var{name}, @var{value}, @dots{})
##
## Compute the Structural Similarity Index (SSIM) @var{ssimval} and optional
## local SSIM map @var{ssimmap} between image @var{A} and reference image
## @var{ref}.
##
## @var{A} and @var{ref} must have the same size and class.  For multichannel
## (e.g., RGB) images, SSIM is computed per channel and averaged.
##
## Optional Name-Value pairs:
## @table @asis
## @item @qcode{"DynamicRange"}
## Positive scalar specifying the dynamic range @var{L} of the input images.
## Defaults to 255 for @code{uint8}, 65535 for @code{uint16}, and 1 for
## floating-point or logical images.
## @item @qcode{"Radius"}
## Positive scalar specifying the standard deviation of the Gaussian
## weighting window (default 1.5, corresponding to an 11-by-11 window).
## @item @qcode{"Exponents"}
## Three-element non-negative vector @code{[@var{alpha}, @var{beta}, @var{gamma}]}
## specifying the weights for luminance, contrast, and structure (default
## @code{[1, 1, 1]}).
## @item @qcode{"RegularizationConstants"}
## Three-element positive vector @code{[@var{C1}, @var{C2}, @var{C3}]}
## (defaults to @code{[(0.01*L)^2, (0.03*L)^2, (0.03*L)^2 / 2]}).
## @end table
##
## Example:
## @example
## ref = imread ("corn.png");
## A = imnoise (ref, "salt & pepper", 0.02);
## [ssimval, ssimmap] = ssim (A, ref);
## @end example
##
## @seealso{psnr, immse}
## @end deftypefn

function [ssimval, ssimmap] = ssim (A, ref, varargin)

  if (nargin < 2)
    print_usage ();
  endif

  if (! isnumeric (A) && ! islogical (A))
    error ("ssim: A must be numeric or logical");
  endif
  if (! isequal (size (A), size (ref)))
    error ("ssim: A and REF must have the same size");
  endif
  if (! strcmp (class (A), class (ref)))
    error ("ssim: A and REF must have the same class");
  endif

  ## Default dynamic range based on image class.
  switch (class (A))
    case "uint8"
      default_L = 255;
    case "uint16"
      default_L = 65535;
    case "int16"
      default_L = 65535;
    case "int8"
      default_L = 255;
    otherwise
      default_L = 1;
  endswitch

  p = inputParser ();
  p.FunctionName = "ssim";
  addParameter (p, "DynamicRange", default_L,
                @(x) isscalar (x) && isreal (x) && x > 0);
  addParameter (p, "Radius", 1.5,
                @(x) isscalar (x) && isreal (x) && x > 0);
  addParameter (p, "Exponents", [1, 1, 1],
                @(x) isnumeric (x) && isreal (x) && numel (x) == 3 && all (x >= 0));
  addParameter (p, "RegularizationConstants", [],
                @(x) isempty (x) || (isnumeric (x) && isreal (x) ...
                                     && numel (x) == 3 && all (x > 0)));
  parse (p, varargin{:});

  L = double (p.Results.DynamicRange);
  radius = double (p.Results.Radius);
  exponents = double (p.Results.Exponents);
  reg = p.Results.RegularizationConstants;

  if (isempty (reg))
    C1 = (0.01 * L) ^ 2;
    C2 = (0.03 * L) ^ 2;
    C3 = C2 / 2;
  else
    C1 = double (reg(1));
    C2 = double (reg(2));
    C3 = double (reg(3));
  endif

  ## Construct normalized 2-D Gaussian window.
  hsize = 2 * ceil (3 * radius) + 1;
  win = fspecial ("gaussian", hsize, radius);

  A_d = double (A);
  ref_d = double (ref);

  n_channels = size (A_d, 3);
  ssimmap = zeros (size (A_d));

  for c = 1:n_channels
    img1 = A_d(:, :, c);
    img2 = ref_d(:, :, c);

    mu1 = imfilter (img1, win, "replicate");
    mu2 = imfilter (img2, win, "replicate");

    mu1_sq = mu1 .^ 2;
    mu2_sq = mu2 .^ 2;
    mu1_mu2 = mu1 .* mu2;

    sigma1_sq = max (0, imfilter (img1 .^ 2, win, "replicate") - mu1_sq);
    sigma2_sq = max (0, imfilter (img2 .^ 2, win, "replicate") - mu2_sq);
    sigma12 = imfilter (img1 .* img2, win, "replicate") - mu1_mu2;

    if (all (exponents == 1))
      num = (2 * mu1_mu2 + C1) .* (2 * sigma12 + C2);
      den = (mu1_sq + mu2_sq + C1) .* (sigma1_sq + sigma2_sq + C2);
      ssimmap(:, :, c) = num ./ den;
    else
      sigma1 = sqrt (sigma1_sq);
      sigma2 = sqrt (sigma2_sq);
      lum = (2 * mu1_mu2 + C1) ./ (mu1_sq + mu2_sq + C1);
      con = (2 * sigma1 .* sigma2 + C2) ./ (sigma1_sq + sigma2_sq + C2);
      str = (sigma12 + C3) ./ (sigma1 .* sigma2 + C3);
      ssimmap(:, :, c) = (lum .^ exponents(1)) .* (con .^ exponents(2)) ...
                         .* (str .^ exponents(3));
    endif
  endfor

  ssimval = mean (ssimmap(:));

endfunction

%!demo
%! ref = uint8 (repmat (0:255, 256, 1));
%! A = imnoise (ref, "salt & pepper", 0.05);
%! [val, map] = ssim (A, ref);
%! printf ("SSIM = %.4f\n", val);

## Test input validation
%!error ssim ()
%!error ssim (ones (4))
%!error ssim (ones (4), ones (5))
%!error ssim (uint8 (ones (4)), double (ones (4)))
%!error ssim (ones (4), ones (4), "DynamicRange", -1)
%!error ssim (ones (4), ones (4), "Radius", 0)
%!error ssim (ones (4), ones (4), "Exponents", [1 1])

%!test
%! ## Identical images have SSIM = 1 everywhere.
%! img = rand (32, 32);
%! [val, map] = ssim (img, img);
%! assert (val, 1, 1e-12);
%! assert (size (map), size (img));
%! assert (map, ones (32, 32), 1e-12);

%!test
%! ## Identical uint8 RGB image has SSIM = 1.
%! img = uint8 (floor (255 * rand (32, 32, 3)));
%! [val, map] = ssim (img, img);
%! assert (val, 1, 1e-12);
%! assert (size (map), size (img));

%!test
%! ## Noisy image has lower SSIM than clean image.
%! ref = uint8 (repmat (linspace (0, 255, 64), 64, 1));
%! A1 = uint8 (min (255, max (0, double (ref) + 5)));
%! A2 = uint8 (min (255, max (0, double (ref) + 40)));
%! assert (ssim (A1, ref) > ssim (A2, ref));
%! assert (ssim (A2, ref) < 1);
