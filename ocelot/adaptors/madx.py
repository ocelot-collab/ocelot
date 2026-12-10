__author__ = 'Sergey Tomin'

from ocelot.cpbd.elements import (
    Bend, Cavity, Drift, Marker, Matrix, Monitor, Quadrupole, Sextupole,
    UnknownElement,
)

def RFcavity(l, volt, lag, harmon):
    rf = Cavity(l = l, volt=volt, id = id)
    rf.lag = lag
    rf.harmon = harmon
    return rf

class MadObj:

    name = ""
    type = ""
    params = ""

    def parse_params(self):
        self.dic_p = {}
        for param in self.params:
            param = param.replace('=', ' ')
            param = param.split()
            self.dic_p[param[0]] = param[1]


def line_transform(file):
    """
    replace ":=" by "="
    replace '!' by '#'
    if there is not ";" at the end line, collect the multiline
    all letters in lowercase
    """
    lines = []
    multiline = ''
    for line in file:
        #print line
        #print line
        line  = line.lstrip()
        if len(line) == 0:
            continue
        #print line
        line = line.replace(':=', '=')
        line = line.replace('!', '#')
        #print line
        multiline += line
        #print  len(multiline), multiline[0]
        if multiline.find(";")<0 and multiline[0] != "#":
            ind = line.find("#")
            multiline = multiline[:ind]
            continue
        else:
            line = multiline
            multiline = ''
        line = line.replace(';', '')
        line = line.lower()
        #print line
        lines.append(line)
    return lines

def find_objects(lines):
    """
    searching mad's objects. if there ara name and ":" it is object
    """
    mad_objs = []
    for line in lines:
        if ":" in line and line[0] != "#":
            madObj = MadObj()
            i = line.find("#")
            line2 = line[:i]
            words = line2.split(",")
            temp = words[0].split()
            madObj.type = temp[-1]
            madObj.name = temp[0].replace(":", "")
            madObj.params = words[1:]
            mad_objs.append(madObj)
    return mad_objs


def subs_objects(mad_objs):
    for i, mo in enumerate(mad_objs):
        for mo2 in mad_objs[i:]:
            if mo.name == mo2.type:
                mo2.type = mo.type
                params = mo.params + mo2.params
                mo2.params = params
    return mad_objs


def parse_obj(mad_objs):
    for mo in mad_objs:
        #print mo.name, mo.type, mo.params
        mo.parse_params()
        #print  mo.name, mo.type, mo.dic_p
    return mad_objs


def replace_objects(lines, mad_objs):
    new_lines = []
    multy_line = ''
    for line in lines:

        if ":" in line and line[0] != "#":
            i = line.find("#")
            line2 = line[:i]
            words = line2.split(",")
            temp = words[0].split()
            name = temp[0].replace(":", "")

            for mo in mad_objs:
                if name == mo.name:
                    line = ""
                    line = mo.name + " = " + mo.type + "("
                    for p in mo.dic_p:
                        line += p + " = " + mo.dic_p[p] +", "
                    line += ")"
        line = line.replace(', )', ')')
        new_lines.append(line)
    return new_lines

def translate(lines):
    lines2 = []
    for line in lines:
        line = line.replace('quadrupole', "Quadrupole")
        line = line.replace('sbend', "Bend")
        #line = line.replace('rbend', "RBend")
        #line = line.replace('bend', "Bend")
        line = line.replace('monitor', "Monitor")
        line = line.replace('matrix', "Matrix")
        line = line.replace('rfcavity', "RFcavity")
        line = line.replace('sextupole', "Sextupole")
        line = line.replace('marker', "Marker")
        line = line.replace('instrument', "UnknownElement")
        line = line.replace('rcollimator', "UnknownElement")
        line = line.replace('ecollimator', "UnknownElement")
        line = line.replace('vkicker', "UnknownElement")
        line = line.replace('hkicker', "UnknownElement")
        line = line.replace('sequence', "Sequence")
        line = line.replace('return', "#return")
        line = line.replace('->', ".")
        line = line.replace('//', "#")
        line = line.replace('centre', "'centre'")
        line = line.replace('at =', "at=")
        lines2.append(line)
        #print line
    return lines2

def c2py(lines):
    lines2 = []
    c_block = False
    for line in lines:
        #remove spases
        #print line
        #line  = line.lstrip()
        #if len(line) == 0:
        #    continue
        #print line
        #for i in range(8,2,-1):
        #    line = line.replace(' '*i, "\t")
        if line[0] != "#" and "{" in line :
            c_block = True
            line = line.replace('{', ": # start operator")
            lines2.append(line)
            continue
        if c_block:
            #line = line.replace('\t', " "*4)
            line = "    " + line
        if line[0] != "#" and "}" in line :
            c_block = False
            line = line.replace('}', "#end operator")
            lines2.append(line)
            continue
        # make operator body of "for" or "if" li
        #line = line.replace('{', ": # start operator")
        #line = line.replace('}', "#end operator")
        #line = line.replace('print, text=', "print ")
        #line = line.replace('print, text =', "print ")
        lines2.append(line)
    return lines2


def collect_sequence(lines):
    seq = []
    first = 1
    lines2 = []
    for line in lines:
        if line.find("at=")>0:
            if line[0] == "#":
                continue
            parts = line.split("at=")
            name = parts[0].replace(",", "")
            name = name.split()[0]
            #print name
            pos = parts[1].replace("\n", "")

            id = " '" + name + "' "
            line = ",".join([name,id, pos])

            ind = line.find("#")
            if ind>0:
                line = line[:ind]
                #print "ind = ", ind == True
            #print line
            if first:
                line = "lattice = [[" + line +"],"
                first = 0
            else:
                line = "[" + line + "],"
            #print line
            seq.append(line)
        line = line.replace("endSequence", "]")
        lines2.append(line)
    return lines2


def lattice_str_from_madx(filename_seq):
    """Translate a trusted source file to Python text for legacy export workflows."""
    f = open(filename_seq,"r")
    lines = line_transform(f)
    mad_objs = find_objects(lines)

    mad_objs = subs_objects(mad_objs)
    mo = parse_obj(mad_objs)
    new_lines = replace_objects(lines, mo)
    lines = translate(new_lines)
    lines = c2py(lines)
    lines = collect_sequence(lines)
    f.close()
    return lines


def save_lattice_str(lines, filename):
    f_new = open(filename, "w")
    for line in lines: f_new.write(line+"\n")
    f_new.close()


def madx_seq2ocelot_seq(list_elem_pos, tot_length, exclude_elems=()):
    seq = []
    azimuth = 0.
    for i, (element, name, centre) in enumerate(list_elem_pos):
        if name in exclude_elems:
            continue
        element.id = name
        drift = Drift(l=centre - element.l / 2 - azimuth, eid=f"drift_{i}")
        azimuth = centre + element.l / 2
        seq.append(drift)
        seq.append(element)
    seq.append(Drift(l=tot_length - azimuth, eid="drift_last"))
    return seq

def madx2ocelot(file_seq, exclude_elems):
    """Read one MAD-X SEQUENCE and return its elements and intervening drifts.

    The reader accepts numeric assignments (including deferred expressions),
    element definitions and templates, and placements with AT. REFER may be
    entry, centre (the default), or exit. Names are case-insensitive and the
    returned IDs are lowercase. Unsupported statements, including macros and
    file inclusion, raise ValueError.
    """
    from ocelot.adaptors._madx_parser import read_sequence

    placements, length = read_sequence(file_seq)
    if isinstance(exclude_elems, str):
        exclude_elems = [exclude_elems]
    return madx_seq2ocelot_seq(placements, length, {name.lower() for name in exclude_elems})


if __name__ == "__main__":
    #name_file = "quadsex_20wig.dat"
    name_file = 'petra3.txt'
    f = open(name_file,"r")
    lines = line_transform(f)
    mad_objs = find_objects(lines)
    mad_objs = subs_objects(mad_objs)
    mo = parse_obj(mad_objs)
    new_lines = replace_objects(lines, mo)
    lines = translate(new_lines)
    lines = c2py(lines)
    lines = collect_sequence(lines)
    for line in lines:
        print (line)
    f.close()
    part_name = name_file.split(".")
    part_name[0] += ".py"
    f_new = open(part_name[0], "w")
    for line in lines:
        f_new.write(line+"\n")
    f_new.close()
























