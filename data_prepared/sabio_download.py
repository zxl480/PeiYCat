#!/usr/bin/python
# coding: utf-8

# Author: QIU YU
# Date: 2024-12-01

import requests
import os

# Extract EC number list from ExPASy, which is a repository of information relative to the nomenclature of enzymes.
def eclist():
    with open('./enzyme.dat', 'r') as outfile:
        lines = outfile.readlines()
    exists = []
    for p in os.listdir('./data/sabio_Ec_data'):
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
def sabio_info(allEC):
    QUERY_URL = 'http://sabiork.h-its.org/sabioRestWebServices/kineticlawsExportTsv'

    # specify search fields and search terms

    # query_dict = {"Organism":'"lactococcus lactis subsp. lactis bv. diacetylactis"', "Product":'"Tyrosine"'}
    # query_dict = {"Organism":'"lactococcus lactis subsp. lactis bv. diacetylactis"',} #saccharomyces cerevisiae  escherichia coli
    # query_dict = {"ECNumber":'"1.1.1.1"',}
    i = 0
    for EC in allEC:
        i += 1
        print('This is %d ----------------------------' % i)
        print(EC)
        query_dict = {"ECNumber": '%s' % EC, }
        query_string = ' AND '.join(['%s:%s' % (k, v) for k, v in query_dict.items()])

        # specify output fields and send request
        query = {'fields[]': ['UniprotID', 'EntryID', 'ECNumber','EnzymeType', 'Organism', 'Reaction',  'Substrate',
                              'Product',  'Parameter', 'temperature', 'pH', 'SabioReactionID'], 'q': query_string}
        # the 'Smiles' keyword could get all the smiles included in substrate and product

        request = requests.post(QUERY_URL, params=query)
        # request.raise_for_status()

        # results
        results = request.text
        # print(results)
        print('---------------------------------------------')

        if results:
            with open('../data/sabio_Ec_data/%s.txt' % EC, 'w', encoding='utf-8-sig') as ECfile:
                ECfile.write(results)


if __name__ == '__main__':
    allEC = eclist()
    sabio_info(allEC)



