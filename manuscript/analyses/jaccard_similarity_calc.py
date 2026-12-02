import pandas as pd
import csv
import numpy as np
from pyhpo import Ontology, HPOSet
import sys
import time
from statistics import median
from Custom_Scoring import *

''' if run as slurm script'''
method = str(sys.argv[1])
infilename = sys.argv[2]
data_info = str(sys.argv[3])
kind = str(sys.argv[4])
term_row=str(sys.argv[5]) ##name of column with phenotype list
id_row = str(sys.argv[6]) ## name of column with patient identifier 


'''manually assign variables'''
# method = 'custom_jaccardIC'
# infilename = 'cohort_id_phenotype_data.csv'
# kind = 'omim'
# term_row = 'Terms' ##name of column with phenotype list
# id_row='ID' ## name of column with patient identifier 
# combine='funSimAvg'
# data_info = 'output_file_identifier'

print('Method: ', method)
print('File name: ', infilename)
print('Title: ', data_info)
print('IC:', kind)

def main():
    timeStart = time.time()
    _ = Ontology()
    patientRows = openFile(infilename)
    patientDict = createPatientDict(patientRows, term_row, id_row)

    broken=[]
    for patient in patientDict:
        term_list = patientDict[patient]
       # print(patient, len(term_list))
        patient_remove = []
        try:
            patient_1 = HPOSet.from_queries(term_list)
        except:
            for term in patientDict[patient]:
                try:
                    ont=Ontology.get_hpo_object(term)
                except:
                    #print(term, 'is not a valid HPO term')
                    #broken.append(patient)
                    broken.append(term)
                   # print(term, patient)
                    patient_remove.append(term)
                    #patientDict.pop(patient)
        #print(patient, len(term_list))
        for term in patient_remove:
            term_list.remove(term)
        patientDict[patient] = term_list

    print(len(set(broken)), '"broken" terms removed')
    # for patient in broken:
    #     patientDict.pop(patient)
    # print(len(patientDict))

    
    combine = 'funSimAvg'
    if 'ID' in patientDict:
        patientDict.pop('ID')
    print(len(patientDict), 'patients are good to go')
    
    score_list, patient_list = calculateSimilarity(patientDict, method, combine,kind)
    row1, all_rows = matrixRows(patient_list, score_list)
    saveSimMatrix(data_info, row1, all_rows)
    timeEnd = time.time()
    print('Time to complete:', timeEnd-timeStart, 'seconds')
    print(data_info, 'saved')



def openFile(infilename):
    rows = pd.read_csv(infilename)
    #rows.columns = rows.iloc[0]
    #rows.columns=['ID', 'Terms']
    return rows

def createPatientDict(new_rows, term_row, id_row):
    ID_list = list(new_rows[id_row])
    patient_dict = {}
    for id in ID_list:
        terms = list(new_rows.loc[new_rows[id_row] == id][term_row])
        #terms = list(new_rows[new_rows['ID'].str.contains(id)]['Terms'])
        termsList = terms[0].split('; ')
        patient_dict[id] = termsList
    return patient_dict


def calculateSimilarity(patient_dict, method,combine="funSimAvg",kind='omim'):
    ''''Calculate similarity matrix.
    Required: patient dictionary, scoring scheme
    Not required: combine (default: funSimAvg); kind(where information content calculated from)(default:omim) '''
    patient_list = list(patient_dict.keys())
    score_dict = {}
    final_score_list = []
    numb_patients = len(patient_list)
    invalid=[]
    for patient in patient_list:
        num=0
        patient1 = patient
        patient1_score_list = []
        for next_patient in patient_list:
            patient2 = next_patient
            #if patient1 == patient2:
            #    simScore= 1 ##NOTE:  THIS IS DIFF! ie "ic" scoring scheme usually doesn't score 1 between a patient and themselves
            if (patient1 + ',' + patient2) in score_dict:
                simScore= score_dict[(patient1 + ',' + patient2)]
            elif (patient2 + ',' + patient1) in score_dict:
                simScore= score_dict[patient2 + ',' + patient1]
            else:
                num+=1
                try:
                    patient_1 = HPOSet.from_queries(patient_dict[patient1])
                except RuntimeError:
                    for term in patient_dict[patient1]:
                        try:
                            ont=Ontology.get_hpo_object(term)
                        except RuntimeError:
                            print(term, 'is not a valid HPO term')
                            invalid.append(term)
                            break
                try:
                    patient_2 = HPOSet.from_queries(patient_dict[patient2])
                except RuntimeError:
                    for term in patient_dict[patient2]:
                        try:
                            ont=Ontology.get_hpo_object(term)
                        except RuntimeError:
                            print(term, 'is not a valid HPO term')
                            invalid.append(term)
                            break
                simScore = patient_1.similarity(patient_2, method=method, kind=kind, combine=combine)
                score_dict[(patient1 + ',' + patient2)] = simScore
            patient1_score_list.append(simScore)
        if len(patient1_score_list) == numb_patients:    
            final_score_list.append(patient1_score_list)
        print(f"{patient1} compared to {num} patients")
    return final_score_list, patient_list


def createArray(final_score_list):
    '''Transforms list of patient similarity scores into an array'''
    match_score_array = np.array(final_score_list)
    return match_score_array

def matrixRows(patient_list, final_score_list):
    all_rows = []
    row1 = patient_list[:]
    row1.insert(0,' ')
    i = 0
    for ID in patient_list:
        new_row = final_score_list[i][:]
        new_row.insert(0,ID)
        all_rows.append(new_row)
        i+=1
    return (row1, all_rows)

def saveSimMatrix(title, row1, all_rows):
    outfilename = str(title) + "_similarity_table.csv"
    with open(outfilename, 'w', newline='') as outfile:
        filewriter = csv.writer(outfile)
        filewriter.writerow(row1)
        for row in all_rows:
            filewriter.writerow(row)
    print(outfilename, " created")

if __name__ == "__main__":
    main()
