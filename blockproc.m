## Copyright (C) 2004 Josep Mones i Teixidor <jmones@puntbarra.com>
## Copyright (C) 2026 Leonardo Araujo <leolca@gmail.com>
##
## This program is free software; you can redistribute it and/or modify it under
## the terms of the GNU General Public License as published by the Free Software
## Foundation; either version 3 of the License, or (at your option) any later
## version.
##
## This program is distributed in the hope that it will be useful, but WITHOUT
## ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
## FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more
## details.
##
## You should have received a copy of the GNU General Public License along with
## this program; if not, see <http://www.gnu.org/licenses/>.

## -*- texinfo -*-
## @deftypefn  {Function File} {@var{B} =} blockproc (@var{A}, [@var{m}, @var{n}], @var{fun})
## @deftypefnx {Function File} {@var{B} =} blockproc (@var{A}, [@var{m}, @var{n}], @var{fun}, @dots{})
## @deftypefnx {Function File} {@var{B} =} blockproc (@var{A}, [@var{m}, @var{n}], [@var{mborder}, @var{nborder}], @var{fun}, @dots{})
## @deftypefnx {Function File} {@var{B} =} blockproc (@var{A}, "indexed", @dots{})
## @deftypefnx {Function File} {@var{B} =} blockproc (@dots{}, "UseParallel", @var{val})
## Processes image in blocks using user-supplied function.
##
## @code{B = blockproc (A, [m, n], fun)} divides image @var{A} in
## @var{m}-by-@var{n} blocks, and passes them to user-supplied function
## @var{fun}, which result is concatenated to build returning matrix
## @var{B}.  If padding is needed to build @var{m}-by-@var{n}, it is added
## at the bottom and right borders of the image.  0 is used as a padding
## value.
##
## @code{B = blockproc (A, [m, n], fun, @dots{})} behaves as described above
## but passes extra parameters to function @var{fun}.
##
## @code{B = blockproc (A, [m, n], [mborder, nborder], fun, @dots{})} behaves
## as described but uses blocks which overlap with neighbour blocks.
## Overlapping dimensions are @var{mborder} vertically and @var{nborder}
## horizontally.  This doesn't change the number of blocks in an image
## (which depends only on @code{size (@var{A})} and @code{[@var{m}, @var{n}]}).
## Adding a border requires extra padding on all edges of the image.  0 is
## used as a padding value.
##
## @code{B = blockproc (A, "indexed", @dots{})} assumes that @var{A} is an
## indexed image, so it pads the image using proper value: 0 for uint8 and
## uint16 images and 1 for double images.  Keep in mind that if
## @qcode{"indexed"} is not specified padding is always done using 0.
##
## The optional Name-Value pair @qcode{"UseParallel"} controls parallel block
## evaluation using the @code{parallel} package (@code{parcellfun}):
## @table @asis
## @item @code{false} or @qcode{"off"} (default)
## Process blocks serially.
## @item @code{true} or @qcode{"on"}
## Process blocks in parallel (requires the @code{parallel} package).
## @item @qcode{"auto"}
## Process blocks in parallel if the @code{parallel} package is available;
## otherwise fall back to serial execution.
## @end table
##
## @seealso{colfilt, inline, bestblk}
## @end deftypefn

function B = blockproc (A, varargin)

  if (nargin < 3)
    print_usage ();
  endif

  ## Normalize optional leading 'indexed' flag and optional [mborder, nborder].
  args = varargin;
  indexed = false;
  if (ischar (args{1}) && strcmp (args{1}, "indexed"))
    indexed = true;
    args(1) = [];
  endif

  if (numel (args) < 2)
    error ("blockproc: required parameters haven't been supplied.");
  endif

  ## Insert default [0, 0] border if 2nd remaining arg is not a numeric vector.
  if (! (isvector (args{2}) && isnumeric (args{2})))
    args = [args(1), {[0, 0]}, args(2:end)];
  endif

  if (numel (args) < 3)
    error ("blockproc: required parameters haven't been supplied.");
  endif

  ## Parse positional args and optional UseParallel via inputParser.
  parser = inputParser ();
  parser.FunctionName = "blockproc";
  parser.KeepUnmatched = false;

  addRequired (parser, "sblk", @(x) isvector (x) && isnumeric (x) && length (x) == 2);
  addRequired (parser, "sborder", @(x) isvector (x) && isnumeric (x) && length (x) == 2);
  addRequired (parser, "fun", @(x) isa (x, "function_handle") ...
                                || isa (x, "inline function") ...
                                || isa (x, "inline") || ischar (x));
  addParameter (parser, "UseParallel", false, ...
                @(x) (islogical (x) && isscalar (x)) ...
                  || (ischar (x) && any (strcmpi (x, {"on", "off", "auto"}))));

  ## Separate any trailing "UseParallel", val pair from extra positional args to fun.
  rest = args(4:end);
  extra_args = rest;
  nv_args = {};
  for k = 1:(numel (rest) - 1)
    if (ischar (rest{k}) && strcmpi (rest{k}, "UseParallel"))
      nv_args = rest(k:(k + 1));
      extra_args = [rest(1:(k - 1)), rest((k + 2):end)];
      break;
    endif
  endfor

  parse (parser, args{1}, args{2}, args{3}, nv_args{:});

  sblk = parser.Results.sblk(:);
  sborder = parser.Results.sborder(:);
  fun = parser.Results.fun;
  use_par_opt = parser.Results.UseParallel;

  if (indexed && ! (isa (A, "uint8") || isa (A, "uint16")))
    padval = 1;
  else
    padval = 0;
  endif

  ## Determine whether to run in parallel.
  run_parallel = false;
  if ((islogical (use_par_opt) && use_par_opt) || strcmpi (use_par_opt, "on"))
    if (! exist ("parcellfun", "file"))
      try
        pkg load parallel;
      catch
        error ("blockproc: UseParallel requires the 'parallel' package");
      end_try_catch
    endif
    run_parallel = true;
  elseif (strcmpi (use_par_opt, "auto"))
    if (exist ("parcellfun", "file"))
      run_parallel = true;
    else
      try
        pkg load parallel;
        run_parallel = true;
      catch
        run_parallel = false;
      end_try_catch
    endif
  endif

  ## Calc needed padding on bottom and right borders.
  sp = mod (-size (A)', sblk);
  if (any (sp))
    A = padarray (A, sp, padval, "post");
  endif

  ## Store A size without border padding to iterate later.
  soa = size (A);

  if (any (sborder))
    A = padarray (A, sborder, padval);
  endif

  eblk = sblk + sborder * 2 - 1;

  if (run_parallel)
    row_idx = 1:sblk(1):soa(1);
    col_idx = 1:sblk(2):soa(2);
    nrows = numel (row_idx);
    ncols = numel (col_idx);
    blocks = cell (nrows, ncols);
    for r_i = 1:nrows
      i = row_idx(r_i);
      for c_i = 1:ncols
        j = col_idx(c_i);
        blocks{r_i, c_i} = A(i:(i + eblk(1)), j:(j + eblk(2)));
      endfor
    endfor

    res = parcellfun (nproc (), @(blk) feval (fun, blk, extra_args{:}), ...
                      blocks, "UniformOutput", false, "VerboseLevel", 0);

    rows_cat = cell (nrows, 1);
    for r_i = 1:nrows
      rows_cat{r_i} = horzcat (res{r_i, :});
    endfor
    B = vertcat (rows_cat{:});
  else
    for i = 1:sblk(1):soa(1)
      r = feval (fun, A(i:(i + eblk(1)), 1:(1 + eblk(2))), extra_args{:});
      for j = (1 + sblk(2)):sblk(2):soa(2)
        r = horzcat (r, feval (fun, A(i:(i + eblk(1)), j:(j + eblk(2))),
                               extra_args{:}));
      endfor
      if (i == 1)
        B = r;
      else
        B = vertcat (B, r);
      endif
    endfor
  endif

endfunction

%!demo
%! blockproc (eye (6), [2, 2], @(x) any (x(:)))
%! # Returns a 3-by-3 diagonal

%!assert (blockproc (eye (6), [2, 2], "sum"),
%!        blockproc (eye (6), [2, 2], @sum))
%!assert (blockproc (eye (6), [2, 2], "sum"),
%!        blockproc (eye (6), [2, 2], @(x) sum (x)))
%!assert (blockproc (eye (6), [1, 2], @sum),
%!        kron (eye (3), [1; 1]))
%!assert (blockproc (eye (6), [2, 2], @(x) any (x(:))),
%!        eye (3) != 0)
%!assert (blockproc (eye (6), [1, 2], [1, 1], @(x) sum (x(:))),
%!        [2,1,0; 3,2,0; 2,3,1; 1,3,2; 0,2,3; 0,1,2])
%!assert (blockproc (eye (6), "indexed", [1, 2], [1, 1], @(x) sum (x(:))),
%!        [8,5,6; 6,2,3; 5,3,4; 4,3,5; 3,2,6; 6,5,8])
%!assert (blockproc (eye (6), [2, 3], [4, 3], @(x) sum (x(:))),
%!        ones (3, 2) * 6)

## Some int* and uint* tests
%!assert (blockproc (eye (6), [2, 2], @(x) int8 (sum (x(:)))),
%!        eye (3, "int8") * 2)

## Padding is 0 even for indexed
%!assert (blockproc (uint8 (eye (6)), [1, 2], [1, 1], @(x) sum (x(:))),
%!        [2,1,0; 3,2,0; 2,3,1; 1,3,2; 0,2,3; 0,1,2])
%!assert (blockproc (uint8 (eye (6)), "indexed", [1, 2], [1, 1], @(x) sum (x(:))),
%!        [2,1,0; 3,2,0; 2,3,1; 1,3,2; 0,2,3; 0,1,2]);
%!assert (blockproc (uint16 (eye (6)), [1, 2], [1, 1], @(x) sum (x(:))),
%!        [2,1,0; 3,2,0; 2,3,1; 1,3,2; 0,2,3; 0,1,2]);
%!assert (blockproc (uint16 (eye (6)), "indexed", [1, 2], [1, 1],
%!                   @(x) sum (x(:))),
%!        [2,1,0; 3,2,0; 2,3,1; 1,3,2; 0,2,3; 0,1,2]);

## Support "inline" functions as long as Octave itself does (bug #59022)
%!assert (blockproc (eye (6), [2, 2], "sum"),
%!        blockproc (eye (6), [2, 2], inline ("sum (x)", "x")))

## Test UseParallel option and input validation
%!error blockproc (eye (4), [2, 2], @sum, "UseParallel", "invalid")
%!error blockproc (eye (4), [2], @sum)

%!test
%! A = reshape (1:36, 6, 6);
%! expected = blockproc (A, [2, 2], @(x) sum (x(:)));
%! assert (blockproc (A, [2, 2], @(x) sum (x(:)), "UseParallel", false), expected);
%! assert (blockproc (A, [2, 2], @(x) sum (x(:)), "UseParallel", "off"), expected);
%! assert (blockproc (A, [2, 2], @(x) sum (x(:)), "UseParallel", true), expected);
%! assert (blockproc (A, [2, 2], @(x) sum (x(:)), "UseParallel", "on"), expected);
%! assert (blockproc (A, [2, 2], @(x) sum (x(:)), "UseParallel", "auto"), expected);
