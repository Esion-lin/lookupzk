"""Terminal entry point for the 256-degree synchronized-extraction profile."""
import parameters
parameters.active=parameters.SYNCHRONIZED
from terminal import main

if __name__=="__main__":
    main()
