#!/usr/bin/python

from python_modules import Tabfile

class Input(Tabfile.Input):


	def readline( self ):

		fields = Tabfile.Input.readline(self)
		fields["length"] = str(int(fields["end"]) - int(fields["start"]) + 1)

		return fields


	def __iter__( self ):

		class Iterator:
			def __init__( self, instance ):
				self.instance = instance
			def __next__( self ):

				self.instance.current_line = self.instance.file_handle.readline()

				if not self.instance.current_line:
					raise StopIteration

				fields = {}
				for (caption,value) in zip( self.instance.header, self.instance.current_line[:-1].split( '\t' ) ):
					fields[caption] = value
				fields["length"] = str(int(fields["end"]) - int(fields["start"]) + 1)

				return fields

			def next(self):
				return self.__next__()

		return Iterator( self )
