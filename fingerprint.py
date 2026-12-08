#!/usr/bin/env python
'''Project: Towards the development of a simple fingerprint representation for
the efficient comparison and clustering of large datasets of RNA sequences
By: Abdulvahab Khardi
First supervisor Name: Irilenia Nobeli
Date: 22/05/2018,12/07/2018
version: v1.0, v1.2.0'''
# importing required module
from sys import argv
import hashlib
import re
from data_mining import seq_data, pall_data
#seq = list_seq()[1][2]
# Enter palindrome file name  in cmd , we using 2ndscore to generate one from RNA sequences
def palindromes(data):
    '''This function take data from a file and return a list of palindromes.
    Each palindrome represented by a four cordinate, two for left steam and two for right steam'''
    palindrome= []
    for i in range(1,len(data)):
        word = data[i]
        energy = float(word[0])
        start = int(word[1])
        lsteam = re.sub('-','',word[5])           #Left steam of a pallindrome,cleaning data
        rsteam = re.sub('-','',word[7])           #Right steam of a pallindrome,cleaning data
        loop = word[6]
        length = int(word[3])
        if energy < 0:
            p = (start,start+len(lsteam)-1,length-len(rsteam)+1,length)
            palindrome.append(p)
    #print(sorted(palindrome))
    return sorted(palindrome)                     # sorting list accrding to start position

def relation(p1,p2):
    '''This function take list of palindromes and return relationship between two palindromes in form of a Letter.
    Where O=overlapping,S=serial,X=exclusive,I=Included'''
    if p1[1] < p2[0] and p1[2] > p2[1] and p1[3] < p2[2]:
        return 'O'
    elif p1[1]<p2[0] and p1[2] > p2[3] :
        return 'I'
    elif p1[3] < p2[0]:
        return 'S'
    else:
        return 'X'

def pgraph():
    '''This function give grapg from each pallindrome (consider as Node) to another pallindrome.
    There is no path between pallindrome having Exclusive(X) relation.
    Rerurns dictionary which has Node as key and list of paths from that node as list'''
    #palindrome = palindromes()
    #print(len(palindrome))
    graph = {}
    for i in range(len(palindrome)):
        path = []
        for j in range(i,len(palindrome)):
            r = relation(palindrome[i],palindrome[j])
            if r != 'X':
                path.append(j)
                graph[i] = path
            else:
                graph[i] = path
    #print(graph)
    return graph

def path(graph,start,p=[]):
    '''This function give complete paths from each pallindrome'''
    p = p + [start]
    if graph[start] == []:
        return [p]
    #if not (start in pgraph):
        #return [p]
    paths = []
    for node in graph[start]:
        if node not in p:
            new_paths = path(graph,node,p)
            for new_path in new_paths:
                paths.append(new_path)
    return paths

def all_paths():
    allpaths = {}
    for i in range(0,len(palindrome)):
        allpaths[i] = path(graph,i)
    return allpaths

def fingerprint():
    '''This function provides a fingerprint for path from each node. We use hashlib to convert
    character presenting relation into a hash number'''
    d_fingerprint = {}
    paths_fingerprint = []
    for node,paths in allpaths.items():
        for path in paths:
            fp = ''
            for i in range(len(path)-1):
                fp += relation(palindrome[path[i]],palindrome[path[i+1]])
                bfp = fp.encode('utf-8')    #turn string into byte string
                hfp = hashlib.sha256(bfp)   #turn bytes into hash object
                index= int(hfp.hexdigest(), 16) % 10**3
                #print(index)
                paths_fingerprint.append(index)
            #paths_fingerprint.append(index)
        d_fingerprint[node] = paths_fingerprint
    return paths_fingerprint


if '__name__ ==__main__':
    seq_list = seq_data(argv[1])
    all_fingerprint = {}
    for seq_name, data in pall_data(argv[1]).items():
        palindrome = palindromes(data)
        graph = pgraph()
        allpaths = all_paths()
        fp = fingerprint()
        all_fingerprint[seq_name] = set(fp)
    i = 0
    for seq_name, fingerprint in all_fingerprint.items():
        i += 1
        #print(f'seq{i}: {seq_name} -> {fingerprint}')
        print(i, ":", seq_name, ">>", fingerprint)
        if i % 10 == 0:
            input('Press Any Key to continue:\n')

    for seq1, fpseq1 in all_fingerprint.items():
        for seq2, fpseq2 in all_fingerprint.items():
            s1=set(fpseq1)
            s2=set(fpseq2)
            s12=s1.intersection(s2)
            tan= len(s12)/(len(s1) + len(s2) - len(s12))
            print("seq1= ",  seq1, " seq2= ", seq2, " len_s1= ", len(s1), " len_s2= ", len(s2), " len_s12=", len(s12), " tanimoto= ", tan)





'''def get_data():
    This function extract data from file in form of List of the words
    filename = sys.argv[1]
    with open(filename,'r') as f:          # open ,read and extrat data from file
        lines = f.read().splitlines()
        #print(lines[1:6])
    data = []                             #list of the all lines in the file in form of word list
    for line in lines:
        info = line.split()
        if info[0] != 'None':       #Eliminating data with no energy or pallindrome.
            data.append(info)
    return data'''
'''def fp():
    dfp = {}
    for k,v in fingerprint.items():
        lfp = []     #key is node and v is all possible paths
        #print('fingerprint for path %d-%d is %s'%v[i])
        for f in v:
            bfp = f.encode('utf-8')    #turn string into byte string
            hfp = hashlib.sha256(bfp)   #turn bytes into hash object
            index= int(hfp.hexdigest(), 16) % 10**3
            #print(index)
            lfp.append(index)
        dfp[k] = lfp
    return dfp
    palindrome=palindromes(data)
    #print(len(palindrome))
    graph = pgraph()
    #print('')
    allpaths = all_paths()
    #print(allpaths)
    #print()
    fp= fingerprint()
    all_fingerprint[seq_name] = set(fp)
    print(all_fingerprint,'\n')'''
