import os
from dotenv import load_dotenv, find_dotenv

if os.environ.get("DEV") is not None:
    load_dotenv(find_dotenv(".env.dev"))
else:
    load_dotenv()
