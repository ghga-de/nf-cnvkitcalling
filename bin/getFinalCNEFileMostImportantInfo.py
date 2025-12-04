#!/usr/bin/python

import sys
import os
import decimal

try:	
		pid = sys.argv[1]
		pp_path = sys.argv[2]
		moi_path = sys.argv[3]
		# #check for third parameter given in case the cnv_parameter file should be found
		# if ( len( sys.argv ) >3):
		# 	parameterFile = sys.argv[3]
		# else:
		# 	parameterFile = 0
		parameterFile = 0
#		print ('%s/%s_ploidy_purity_2D.txt'% (pp_path, pid) )
		ppFile = open('%s/%s_ploidy_purity_2D.txt'% (pp_path, pid) )

		distances = []
		ploidies = []
		entries =[]
		for line in ppFile:
			#colnames ppFile: ploidy ploidy_factor purity distance
			if line.startswith("ploidy"):
				continue
			if line.startswith("#"):
				continue
			if line == "\n":
				continue
			fields = line.rstrip("\n").split("\t")
			distances.append(float(fields[3]) )
			ploidies.append(float(fields[1]) )
			entries.append(fields)
		contin=1
except:
		print "FILE for %s does not exist"% pid
		contin = 0

if contin==1:
		m = min( [ abs( j-2.0 ) for j in ploidies ] )
		index = [i for i,j in enumerate(ploidies) if abs(j-2.0)==m ]
		# index = [0]
		ploidy = str(decimal.Decimal(str(entries[index[0]][1])).normalize())
		purity = str(decimal.Decimal(str(entries[index[0]][2])).normalize())

		if parameterFile != "1":
			# print "%s/%s_most_important_info%s_%s.txt"% ( moi_path, pid, entries[index[0]][1], entries[index[0]][2] )
			print "%s/%s_most_important_info%s_%s.txt"% ( moi_path, pid, ploidy, purity )
		else:
			# print "%s/%s_cnv_parameter_%s_%s.txt"% ( moi_path, pid, entries[index[0]][1], entries[index[0]][2] )
			print "%s/%s_cnv_parameter_%s_%s.txt"% ( moi_path, pid, ploidy, purity )

