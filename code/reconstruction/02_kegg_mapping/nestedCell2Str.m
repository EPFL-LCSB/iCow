% Custom function to convert nested cell arrays to strings
function str = nestedCell2Str(c)
    if iscell(c)
        str = '{';
        for i = 1:numel(c)
            if i > 1
                str = [str ', '];
            end
            str = [str nestedCell2Str(c{i})];
        end
        str = [str '}'];
    elseif isnumeric(c)
        str = num2str(c);
    else
        str = c;
    end
end
