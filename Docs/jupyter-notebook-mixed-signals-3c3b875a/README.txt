The use of Jupyter Notebooks has a few of software prerequisites:

1.	Install Jupyter Notebooks via:
	a. 	Anaconda installer (may result in second Python installation):
		- Go to https://www.anaconda.com/download/ and follow the 
			instructions to install Anaconda for the correct OS.
		- Once Anaconda is installed, open the program and press the "Launch" 
			button under Jupyter.
	
	b.	Command line (requires prior Python installation):
		- Find the directory in which Python is installed
		
		- From the Python install directory run a terminal window and run the 
			following commands. This will install Jupyter into the Python 
			"Scripts" directory:
			
				----------------------------------------------------
				python -m pip install --upgrade pip --user
				python -m pip install jupyter --user
				----------------------------------------------------
			
		- Allow the installation to take place. To run Jupyter notebook, type 
			the following command (in the same directory as before):
			
				----------------------------------------------------
				jupyter notebook
				----------------------------------------------------
		
2.	The system default browser should now open an instance of Jupyter. 

3.	Depending on the method used above, unzip the downloaded *.ipynb and 
	dwfconstants.py files into the following location:
		a. Anaconda installer (run the program at least once before this step):
			Directory chosen during installation. Place files on the same 
			level as the ".acanconda" directory.
	
		b. Command line:
			"Scripts" subdirectory in the Python install directory.
	
4. 	The *.ipynb file should now appear in the Jupyter tab in the browser. 
	Double click it and the file will open in a new tab.

5. 	Read the instructions/comments and press the "Run" button for each block 
	of code. Ensure the Analog Discovery device is plugged into a USB port.
		