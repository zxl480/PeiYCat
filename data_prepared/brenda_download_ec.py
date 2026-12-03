#!/usr/bin/python
# coding: utf-8

# Author: QIU YU
# Date: 2024-12-9

import requests
import os

# Extract EC number list from ExPASy, which is a repository of information relative to the nomenclature of enzymes.
def eclist():
    with open('./enzyme.dat', 'r') as outfile:
        lines = outfile.readlines()
    exists = []
    for p in os.listdir('./data/brenda_Ec_data'):
        p = p.replace('.txt', '')
        exists.append(p)
    ec_list = list()

    for line in lines:
        if line.startswith('ID'):
            ec = line.strip().split('  ')[1]
            if ec not in exists:
                ec_list.append(ec)
    # print(ec_list)
    print(len(ec_list))  # 7906
    return ec_list


# print(eclist())
def ec_info(allEC):

    # specify search fields and search terms

    # query_dict = {"Organism":'"lactococcus lactis subsp. lactis bv. diacetylactis"', "Product":'"Tyrosine"'}
    # query_dict = {"Organism":'"lactococcus lactis subsp. lactis bv. diacetylactis"',} #saccharomyces cerevisiae  escherichia coli
    # query_dict = {"ECNumber":'"1.1.1.1"',}
    i = 0
    for EC in allEC:
        i += 1
        print('This is %d ----------------------------' % i)
        print(EC)
        QUERY_URL = ('https://www.brenda-enzymes.org/result_download.php?a=44&RN=&RNV=&os=&pt=&FNV=1&tt=&SYN'
                     '=&Textmining=&W[1]={}&T[1]=1&W[2]=&W[3]=&T[3]=1&V[3]=1&W[4]=&T[4]=2&V[4]=1&W[5]=&T[5]=2&V['
                     '5]=1&W[6]=&T[6]=2&W[8]=&T[8]=2&V[8]=1&nolimit=1').format(EC)

        response = requests.get(QUERY_URL)
        results = response.text
        # print(results)
        print('---------------------------------------------')

        if results:
            with open('./data/brenda_Ec_data/%s.txt' % EC, 'w', encoding='utf-8-sig') as ECfile:
                ECfile.write(results)


if __name__ == '__main__':
    allEC = eclist()
    ec_info(allEC)



