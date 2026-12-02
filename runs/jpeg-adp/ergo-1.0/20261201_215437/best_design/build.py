import re
src = open('starting_point.v').read()
def get_module(src, name):
    start = src.index('module ' + name)
    end = src.index('endmodule', start) + len('endmodule')
    return src[start:end]
opt = open('design_opt1.v').read()
opt = re.sub(r'^`define jpeg_idct_2d.*?`undef jpeg_idct_2d\n', '', opt, flags=re.S|re.M)
transpose = get_module(src, 'jpeg_idct_transpose') + '\n\n' + get_module(src, 'jpeg_idct_transpose_ram')
open('design_opt1_full.v','w').write(opt + '\n\n' + transpose + '\n')
print('ok')
