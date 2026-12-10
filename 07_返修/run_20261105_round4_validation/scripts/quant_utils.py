"""Parse statistical fields without modifying original Windows kallisto output."""
import json,re
def read_run_info(path):
 text=path.read_bytes().decode('utf-8',errors='replace')
 try:return json.loads(text)
 except json.JSONDecodeError:
  # kallisto 0.46.1 on Windows writes the command's backslashes unescaped.
  # Drop only that non-statistical string; the executed argument list is saved separately.
  text=re.sub(r'(?m)^(\s*)"call"\s*:.*$',r'\1"call": "Windows command recorded in command.json"',text)
  return json.loads(text)
