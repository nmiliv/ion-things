function [val] = lerp2d2(pos, max, arr1, arr2)
arguments
    pos
    max
    arr1
    arr2 = zeros(size(arr1));
end
% this version takes raw coordinates and the maximum values (assuming the
% coordinate space starts at (0, 0) and extends into the first quadrant)
indeces = pos ./ max .* (size(arr1) - 1);
fractions = mod(indeces, 1);
indeces = floor(indeces) + 1; % why does matlab start counting at 1

% if all(fractions ~= 0)
    % regular algorithm
    bottom = (1 - fractions(1)) .* [arr1(indeces(1), indeces(2)), arr2(indeces(1), indeces(2))] + fractions(1) * [arr1(indeces(1) + 1, indeces(2)), arr2(indeces(1) + 1, indeces(2))];
    top = (1 - fractions(1)) .* [arr1(indeces(1), indeces(2) + 1), arr2(indeces(1), indeces(2) + 1)] + fractions(1) * [arr1(indeces(1) + 1, indeces(2) + 1), arr2(indeces(1) + 1, indeces(2) + 1)];
    val = bottom + fractions(2) * (top - bottom);
% elseif fractions(1) ~= 0
%     % case if (2) == 0, in this case we don't need top
%     val = arr(indeces(1), indeces(2)) + fractions(1) * (arr(indeces(1) + 1, indeces(2)) - arr(indeces(1), indeces(2)));
% elseif fractions(2) ~= 0
%     % case if (1) == 0
%     val = arr(indeces(1), indeces(2)) + fractions(2) * (arr(indeces(1), indeces(2) + 1) - arr(indeces(1), indeces(2)));
% else
%     % both fractions are 0
%     val = arr(indeces(1), indeces(2));
% end
end